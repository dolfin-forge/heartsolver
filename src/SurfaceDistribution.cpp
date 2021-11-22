// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.

//Written by Jeannette Sp�hler 2010
//First added:  2011-07-25
//Last change: 2017-06-25

//This class is used to map all new vertices (originated from refinement) to a facet of the original, rough mesh.

#include <iostream>
#include <fstream> 
#include <string>
#include <queue>
#include <algorithm>
#include <mpi.h>
#include <dolfin/mesh/Mesh.h>
//#include <dolfin/mesh/MeshValues.h>
#include <dolfin/mesh/entities/Vertex.h>
#include <dolfin/mesh/entities/Cell.h>
#include <dolfin/mesh/entities/Facet.h>
#include <dolfin/mesh/celltypes/CellType.h>
#include <dolfin/main/MPI.h>
#include <dolfin/common/constants.h>
#include <ufc.h>
#include "SurfaceDistribution.h"
#include "BF.h"
#include "MeanPressure.h"
//#include <AdaptiveRefinementProjectVector.h>

using namespace dolfin;
using namespace dolfin::unicorn;

//-----------------------------------------------------------------------------
SurfaceDistribution::SurfaceDistribution(Mesh& mesh, 
    std::vector<MeshFunction<double>*>& surf_mesh_funcs, 
    std::vector<MeshFunction<double>*>& velo_mesh_funcs, 
    MeshFunction<dolfin::size_t>& sub_domains_facets,
    MeshFunction<dolfin::size_t>& sub_domains_nodes,
    dolfin::size_t& fix_point,
    dolfin::size_t& fix_point_core,
    Function& boolbc, 
    Form& fform, 
    Function& testsurface, 
    real centrum[], 
    dolfin::size_t& mitral_point,
    dolfin::size_t& mitral_point_core, 
    Function& backup, 
    real hmin)
{

  if(dolfin::MPI::rank() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

  //Reading the original surface samples, in serial
  dolfin_set("Mesh read in serial", true);
  Mesh mesh_org(UMU_DATA_DIR+"InitialSurfaceMesh.xml");//Surface mesh

  BoundaryMesh bmesh = mesh_org.exterior_boundary();
  double intervals[NO_SAMPLES];
  SurfaceDistribution::readsurface(mesh_org, surf_mesh_funcs_old, velo_mesh_funcs_old, &intervals[0]); 
  dolfin_set("Mesh read in serial", false);

  //Calculating the fix point  
  BoundaryMesh boundary_mesh = mesh.exterior_boundary();
//  MeshFunction<dolfin::size_t>* vertex_map = 0;
//  MeshFunction<dolfin::size_t>* cell_map = 0;
  real z_apex = 1000.0;
  //real x_apex = 1000.0;//for tracking the mitral point
  real z_outflow = 0.0;
  real z_outflow_total = 0.0;

  if(boundary_mesh.num_cells()) 
  {
//    vertex_map = boundary_mesh.data().meshFunction("vertex map");
//    cell_map = boundary_mesh.data().meshFunction("cell map");

    for (VertexIterator vertex(boundary_mesh); !vertex.end(); ++vertex)
    {
      if (vertex->x()[1]<z_apex)
      {
//        Vertex xv(mesh, vertex_map->get(*vertex));
//        fix_point=mesh.distdata().get_global(xv.index(),0);
        Vertex vb(mesh, boundary_mesh.vertex_index(*vertex));
	fix_point = vb.global_index();
        z_apex = vb.x()[1];
      }
      if (vertex->x()[2]>z_outflow)
      {
//        Vertex xv(mesh, vertex_map->get(*vertex));
        Vertex vb(mesh, boundary_mesh.vertex_index(*vertex));
        z_outflow = vb.x()[1];
      }
    }
  }

  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);

  struct {
    real z_apex;
    int fix_root;
  } in, out;


  in.z_apex = z_apex;
  in.fix_root = MPI::rank();

  MPI_Allreduce(&in,&out, 1, MPI_DOUBLE_INT,MPI_MINLOC, dolfin::MPI::DOLFIN_COMM); 
  MPI_Bcast(&fix_point, 1 ,MPI_UNSIGNED, out.fix_root, dolfin::MPI::DOLFIN_COMM);
  fix_point_core = out.fix_root;
  MPI_Allreduce(&z_outflow,&z_outflow_total, 1, MPI_DOUBLE,MPI_MAX, dolfin::MPI::DOLFIN_COMM);


  //Find facet on the original mesh for the new vertices and defined their position geometrially
  Cell c(mesh, 0);
  size_t local_dim = c.num_entities(0);
  size_t*  indices = new size_t[mesh.num_vertices()];
  SurfaceDistribution::BoundaryBC(fform, mesh, boolbc, &indices[0]);
//  MeshFunction<real> vertex_u(mesh, 0);
  MeshValues<real, Vertex, 1> vertex_u(mesh, 0);
//  vertex_u.init(mesh, 0);
//  vertex_u = 0.0;

  MeshValues<real, Vertex, 1> vertex_s(mesh, 0);
//  MeshFunction<real> vertex_s(mesh);
//  vertex_s.init(mesh, 0);
//  vertex_s = 0.0;

  MeshValues<real, Vertex, 1> vertex_l(mesh, 0);
//  MeshFunction<real> vertex_l(mesh);
//  vertex_l.init(mesh, 0);
//  vertex_l = 0.0;

  MeshValues<real, Vertex, 1> vertex_wrong(mesh, 0);
//  MeshFunction<real> vertex_wrong(mesh);
//  vertex_wrong.init(mesh, 0); 
//  vertex_wrong = 0.0; 

  //  dolfin_set("GTS Tolerance", 1.0e-2);
  //  dolfin_set("GTS BB Tolerance", 1.0e-4);
  //dolfin_set("Geometrical Tolerance Triangle", 1.0e-2);

  real gmarg = hmin*1.0e-2;//Defines size of detection cube
  MeshValues<size_t, Vertex, 1> sub_domains_nodes_org(mesh_org, 0);
//  MeshFunction<dolfin::size_t> sub_domains_nodes_org(mesh_org);
//  sub_domains_nodes_org.init(mesh_org, 0);

  dolfin_set("output destination", "terminal");
  //intersection detector is applied on a volume and not surface. This way was more robust.
  SurfaceDistribution::findbyDetectorRobust(mesh_org, bmesh, mesh, boundary_mesh, gmarg, Iter, points, diff_vu, diff_wu,  s, u, s_denominator, s_numerator,  missing, vertex_s,vertex_u, vertex_l, vertex_tree, boolbc, testsurface, sub_domains_nodes_org, backup);

  if(dolfin::MPI::rank() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

  message("detect");


  //For the new vertices, find the area (inflow, outflow) they belong to  
  dolfin_set("Mesh read in serial", true);
  Mesh mesh_surf(UMU_DATA_DIR+"RefinedSurfaceMesh.xml"); 
  //MeshFunction<int> sub(mesh_surf, UMU_DATA_DIR + "label.xml"); //TODO:
  MeshValues<real, Cell> sub(mesh_surf);
  File(UMU_DATA_DIR + "label.xml") >> sub;

  MeshValues<size_t, Vertex, 1> sub_domains_nodes_Org(mesh_surf, 0);
//  MeshFunction<dolfin::size_t> sub_domains_nodes_Org(mesh_surf);
//  sub_domains_nodes_Org.init(mesh_surf, 0);

  MeshValues<int, Vertex, 1> cell_refinement_marker(mesh_surf, 0);
//  MeshFunction<int> cell_refinement_marker(mesh_surf);
//  cell_refinement_marker.init(mesh_surf.topology().dim());
//  cell_refinement_marker = 0;

//  sub_domains_nodes_Org = 0;

  for (CellIterator facet(mesh_surf); !facet.end(); ++facet) 
  {
    int markers[NO_SUBDOMAINS+1] = {0, 0, 0, 0, 0};
    size_t boundary = sub.get(*facet);

    if(boundary > 0)
    {
      Facet fc(mesh_surf,facet->index());
      cell_refinement_marker(fc.index()) = boundary;

      for (VertexIterator vertex(*facet); !vertex.end(); ++vertex) {
        sub_domains_nodes_Org(vertex->index()) = boundary;
      }
    }
  }
  dolfin_set("Mesh read in serial", false);

  gmarg = hmin*1.0-4;//Defines size of detection cube-4
  SurfaceDistribution::findSurface(mesh_surf, bmesh, mesh, boundary_mesh, gmarg, Iter,boolbc, testsurface, sub_domains_nodes_Org, z_outflow_total);
  testsurface.vector().apply();

  //Define the new surface functions
  dolfin_set("Geometrical Tolerance Triangle", 0.0);
  SurfaceDistribution::defineSurfaceFunctions(mesh, mesh_org, surf_mesh_funcs, velo_mesh_funcs, surf_mesh_funcs_old, velo_mesh_funcs_old, intervals, MapIterator, surf_points, velopoints, diff_vu, diff_wu, diff_vu_velo, diff_wu_velo, s, u, vertex_s, vertex_u, vertex_l, boolbc);  

  //define surface domains (2-dim)
  dolfin_set("Geometrical Tolerance Triangle", 0.0);
  SurfaceDistribution::preparesurface(sub_domains_nodes,sub_domains_facets, boundary_mesh, mesh, receive_surface, testsurface);


}

//------------------------------------------------------------------------------------------------------------------------------------------
SurfaceDistribution::~SurfaceDistribution()
{
  for (int i = 0; i < DIM*NO_SAMPLES; ++i){
    delete surf_mesh_funcs_old[i];
    delete velo_mesh_funcs_old[i];
  } 
}


//------------------------------------------------------------------------------------------------------------------------------------------
void SurfaceDistribution::readsurface(Mesh& mesh, 
    std::vector<MeshFunction<double>*>& surf_mesh_funcs, 
    std::vector<MeshFunction<double>*>& velo_mesh_funcs, 
    double intervals[])
{	// load surface meshes from dolfin files

  for (int i = 0; i < NO_SAMPLES; ++i) 
  {
    int m = (i)+NO_SAMPLES;

    for (int j = 0; j < DIM; ++j) 
    {

      std::ostringstream buf_osstr;
      if (i < 10) 
        buf_osstr << "0";

      buf_osstr << i << "." << static_cast<char>('x'+j); // 0=x 1=y 2=z

      std::string surf_file_name = UMU_DATA_DIR + "frame."+buf_osstr.str() + ".xml";
      double *recv_buff = new double[mesh.num_vertices()];

      if(dolfin::MPI::rank() == 0)
      {
        MeshValues<real, Cell> mesh_fun(mesh);
        File(surf_file_name) >> mesh_fun;
        // surf_mesh_funcs.push_back(new MeshFunction<double>(mesh, surf_file_name)); TODO:
        surf_mesh_funcs.push_back(mesh_fun));

        int counter  = 0;

        for (VertexIterator vertex(mesh); !vertex.end(); ++vertex) 
        {
          recv_buff[counter] = (*surf_mesh_funcs[DIM*(m%NO_SAMPLES)+j])(*vertex);
          counter +=1;
        }
      }

      MPI_Bcast(&recv_buff[0], mesh.num_vertices(),MPI_DOUBLE, 0 , dolfin::MPI::DOLFIN_COMM);

      if(dolfin::MPI::rank() > 0)
      {
        surf_mesh_funcs.push_back(new MeshValues<double, Vertex, 1>(mesh,0));
        int counter = 0;

        for (VertexIterator vertex(mesh); !vertex.end(); ++vertex) 
        {
          (*surf_mesh_funcs[DIM*(m%NO_SAMPLES)+j])(vertex->index()) = recv_buff[counter];
          counter +=1;
        }
      }
      delete[] recv_buff;
    }
  }
  for (int i = 0; i < NO_SAMPLES; ++i)
    intervals[i] = (sample_times[i+1] - sample_times[i])/1000.0; // now in seconds

  // calculate velocities (=derivatives) of the boundary nodes at the sample times
  for (int i = 0; i < NO_SAMPLES; ++i) {
    int m = i+NO_SAMPLES;
    double mmm1 = 1/intervals[(m-1)%NO_SAMPLES];
    double mp1m = 1/intervals[m%NO_SAMPLES];

    for (int j = 0; j < DIM; ++j) {
      velo_mesh_funcs.push_back(new MeshValues<double, Vertex, 1>(mesh, 0));
      for (VertexIterator vertex(mesh); !vertex.end(); ++vertex) {
        (*(velo_mesh_funcs[DIM*(m%NO_SAMPLES)+j]))(*vertex) = 0.5
          * (  (mmm1 - mp1m) * (*(surf_mesh_funcs[DIM*((m  )%NO_SAMPLES)+j]))(*vertex)
              + (-mmm1)       * (*(surf_mesh_funcs[DIM*((m-1)%NO_SAMPLES)+j]))(*vertex)
              + (mp1m)        * (*(surf_mesh_funcs[DIM*((m+1)%NO_SAMPLES)+j]))(*vertex));
      }
    }
  }
}


//-----------------------------------------------------------------------------
void SurfaceDistribution::findbyDetectorRobust(Mesh& mesh_org, 
    BoundaryMesh& bmesh,
    Mesh& mesh, 
    BoundaryMesh& boundary_mesh, 
    real gmarg, 
    std::vector<dolfin::size_t>::iterator& Iter,
    real points[], 
    real diff_vu[], 
    real diff_wu[], 
    real s, 
    real u, 
    real s_denominator, 
    real s_numerator, 
    std::vector<dolfin::size_t>& missing, 
    MeshFunction<real>& vertex_s, 
    MeshFunction<real>& vertex_u, 
    MeshFunction<real>& vertex_l, 
    std::map<dolfin::size_t,EdgeVertex>& vertex_tree, 
    Function& boolbc,
    Function& testsurface,
    MeshValues<size_t, Vertex, 1>& sub_domains_nodes_org, 
    Function& backup)
{
  real ivalue = real(INFLOW_BOUNDARY);
  real ovalue = real(OUTFLOW_BOUNDARY);
  real wvalue = real(WALL_BOUNDARY);
  real wovalue = real(WALL_OUTFLOW_BOUNDARY);

//  MeshFunction<dolfin::size_t>* vertex_map_org = bmesh.data().meshFunction("vertex map");
//  MeshFunction<dolfin::size_t>* vertex_map = 0;
//  MeshFunction<dolfin::size_t>* cell_map_org_p = bmesh.data().meshFunction("cell map");
//  MeshFunction<dolfin::size_t>* cell_map_p = 0;
  real l; 
//  MeshFunction<dolfin::size_t>& cell_map_org = *cell_map_org_p;//FIX ME_: double function

  BoundaryMesh ib(mesh,BoundaryMesh::Type::full ); //TODO:
  ib.init_local(mesh);
//  vertex_map = ib.data().meshFunction("vertex map");   
  real value = 0.0;
  size_t number = 1;
  size_t gi = 0;
  real backup_value = 0.0;
  IntersectionDetector detector(mesh_org);
  for (VertexIterator vertex(ib); !vertex.end(); ++vertex){
//    Vertex vb(mesh,  vertex_map->get(vertex->index()));
    Vertex vb(mesh, ib.vertex_index(*vertex));
//    gi=(mesh.distdata().get_global(vb.index(),0));
    gi = vb.global_index();
    boolbc.vector().get(&value, number,&gi);
    if(value > 0.0){
      Point pref;

      if(!mesh.distdata()[0].is_ghost(vb.index())){
        testsurface.vector().set(&wvalue, number,&gi);
        for (int m = 0; m < DIM; m++)
          pref[m]=vb.x()[m];

        bool found = false;
        real ref = 0.0;
        for(int ii = -1; ii <= 1; ii++)
        {
          for(int jj = -1; jj <= 1; jj++)
          {
            for(int kk = -1; kk <= 1; kk++)
            {
              Point p(pref[0] + gmarg*ii, pref[1] + gmarg*jj, pref[2] + gmarg*kk);
              std::vector<dolfin::size_t> cells;  
              detector.overlap(p, cells);
              if(!found)
              {

                if(cells.size()>0)
                {
                  EdgeVertex facetvertices;
                  facetvertices.v1 = 0;
                  facetvertices.v2 = 0;
                  facetvertices.v3 = 0;
                  real s_u = 1e8;
                  real s_old = 1e8;
                  real u_old = 1e8;

                  for ( Iter =cells.begin( ) ; Iter !=cells.end( ) ; Iter++ )
                  {

                    Cell cell_org(mesh_org, *Iter);

                    int facet_index_org = -1;
                    int facet_index = -1;
                    {

                      int counter = 0;
                      Cell c(mesh_org, *Iter);
                      Point mp = c.midpoint();
                      Point n; 

                      found = true;

                      for (VertexIterator vl(c); !vl.end();++vl){
                        Vertex vx(mesh_org, vl->index());
                        counter +=1;
                        switch (counter){
                          case 1 :
                            facetvertices.v1 = vx.index();
                            for (int m = 0; m < DIM; m++)
                              points[(counter-1)*DIM+m] = vx.x()[m];
                            break;

                          case 2 :
                            facetvertices.v2 = vx.index();
                            for (int m = 0; m < DIM; m++)
                              points[(counter-1)*DIM+m] = vx.x()[m];
                            break;

                          case 3 :
                            facetvertices.v3 = vx.index();
                            for (int m = 0; m < DIM; m++)
                              points[(counter-1)*DIM+m] = vx.x()[m];
                            break;

                        }
                      }



                      size_t  diff_pv[DIM];
                      size_t diff_pw[DIM];
                      Point pp, ppv, ppw;
                      int wzero = 0;
                      int vzero = 0;
                      int ind1, ind2, ind3;
                      std::vector<int> indw;
                      std::vector<int> indv;
                      real pivo=0.0;
                      std::vector<int>::iterator indit;

                      for (int j=0;j<DIM; j++){
                        diff_vu[j] = (points[j+DIM]-points[j]);
                        diff_wu[j] = (points[j+2*DIM]-points[j]);
                        ppv[j] = diff_vu[j];
                        ppw[j] = diff_wu[j];
                      }
                      //rectangular to plane
                      Point a; 
                      a = ppw.cross(ppv);
                      real anorm = a.norm();
                      for (int j=0;j<DIM; j++){
                        a[j] = a[j]/anorm;
                      }
                      real A[DIM*DIM];
                      real I[DIM*DIM];
                      real B[DIM];
                      real a11, a12, a13, a21, a22, a23, a31, a32, a33, b1, b2, b3;
                      int NRHS = 1;//number of right hand side
                      int N = DIM; //same as LDB
                      int INFO;
                      int IPIV[DIM];
                      A[0] = a[0];//lanpack works in columns 
                      A[1] = a[1];
                      A[2] = a[2];
                      A[3] = diff_vu[0];
                      A[4] = diff_vu[1];
                      A[5] = diff_vu[2];

                      A[6] = diff_wu[0];
                      A[7] = diff_wu[1];
                      A[8] = diff_wu[2];
                      B[0]=vb.x()[0]-points[0];
                      B[1]=vb.x()[1]-points[1];
                      B[2]=vb.x()[2]-points[2];
                      //solution saved in B as well
                      //   dgesv_(&N, &NRHS, &A[0],&N, &IPIV[0], &B[0], &N, &INFO); 
                      if(INFO)
                        error("dges failed");
                      real detA = A[0]*A[4]*A[8]+A[3]*A[7]*A[2]+A[6]*A[1]*A[5]-A[6]*A[4]*A[2]-A[7]*A[5]*A[0]-A[8]*A[3]*A[1];
                      I[0] = A[4]*A[8]-A[7]*A[5];
                      I[3] = -(A[3]*A[8]-A[6]*A[5]);
                      I[6] = A[3]*A[7]-A[6]*A[4];

                      I[1] = -(A[1]*A[8]-A[7]*A[2]);
                      I[4] = A[0]*A[8]-A[6]*A[2];
                      I[7] = -(A[0]*A[7]-A[6]*A[1]);

                      I[2] = A[1]*A[5]-A[4]*A[2];
                      I[5] = -(A[0]*A[5]-A[3]*A[2]);
                      I[8] = A[0]*A[4]-A[3]*A[1];

                      l = (1.0/detA)*(I[0]*B[0]+I[3]*B[1]+I[6]*B[2]);//B[0];				      
                      s = (1.0/detA)*(I[1]*B[0]+I[4]*B[1]+I[7]*B[2]);//B[1];
                      u = (1.0/detA)*(I[2]*B[0]+I[5]*B[1]+I[8]*B[2]);//B[2];
                      //				      if(fabs(detA)>10)

                      vertex_s(vb.index()) = s;
                      vertex_u(vb.index()) = u;
                      vertex_l(vb.index()) = l;
                      vertex_tree[vb.index()] = facetvertices;
                      backup_value = 1.0;
                      backup.vector().set(&backup_value, number, &gi); 
                    }
                    break; 
                  }
                }
              }
            }
          }
        }

        if(!found){
          std::cout<<"not found"<<pref[0]<<" " <<pref[1]<<" " <<pref[2]<<std::endl;
          real wrong = 100.0;
          backup_value = 0.0;
          backup.vector().set(&backup_value, number, &gi); 
        }
      }
    }
  }
  testsurface.vector().apply();
}

//-----------------------------------------------------------------------------
void SurfaceDistribution::preparesurface(MeshFunction<dolfin::size_t>& sub_domains_nodes, 
    MeshFunction<dolfin::size_t>& sub_domains_facets, 
    BoundaryMesh& bmesh, 
    Mesh& mesh, 
    std::map<dolfin::size_t, dolfin::size_t >& receive_surface, 
    Function& testsurface)
{  
  MeshValues<size_t, Vertex, 1> cell_subdomains_marker(mesh, 0);
//  MeshFunction<dolfin::size_t> cell_subdomains_marker(mesh);
//  cell_subdomains_marker.init(mesh.topology().dim());
//  cell_subdomains_marker = 0;
  // load the boundary marker for the sub domains: inflow, outflow, wall
  std::map<dolfin::size_t, dolfin::size_t >::iterator ghost_surface_it;
  ghost_surface_it = receive_surface.begin();
  // convert from 0-dim mesh function (nodes) to 2-dim mesh function (faces)
  if(bmesh.num_cells()){
//    MeshFunction<dolfin::size_t>* vertex_map = bmesh.data().meshFunction("vertex map");
//    MeshFunction<dolfin::size_t>* cell_map = bmesh.data().meshFunction("cell map");
    real value = 0.0;
    size_t number = 1;
    size_t gi=0;

    for (CellIterator facet(bmesh); !facet.end(); ++facet) {
      int markers[NO_SUBDOMAINS+1] = {0, 0, 0, 0, 0};
      for (VertexIterator vertex(*facet); !vertex.end(); ++vertex) {
//        gi=(mesh.distdata().get_global(vertex_map->get(vertex->index()),0));
        Vertex vb(mesh, bmesh.vertex_index(*vertex));
	gi = vb.global_index();
        testsurface.vector().get(&value, number,&gi);
        markers[int(value)] += 1;
      }

      for (int i = 0; i < NO_SUBDOMAINS+1; ++i) 
        if (markers[SUB_DOMAIN_PRIORITIES[i]]) {
//          sub_domains_facets.set(cell_map->get(facet->index()),SUB_DOMAIN_PRIORITIES[i]);
          sub_domains_facets(bmesh.facet_index(*facet)) = SUB_DOMAIN_PRIORITIES[i];
//          Facet fc(mesh, cell_map->get(facet->index()));
          Facet fc(mesh, bmesh.facet_index(*facet));
          Cell cc(mesh, fc.entities(mesh.topology().dim())[0]);
          cell_subdomains_marker(cc.index()) = SUB_DOMAIN_PRIORITIES[i];
          if(i == 0){
            if(markers[SUB_DOMAIN_PRIORITIES[i]]<3){
//              sub_domains_facets.set(cell_map->get(facet->index()),SUB_DOMAIN_PRIORITIES[1]);
              sub_domains_facets(bmesh.facet_index(*facet)) = SUB_DOMAIN_PRIORITIES[1];
              cell_subdomains_marker(cc.index()) = SUB_DOMAIN_PRIORITIES[1];
            }
          }
          break;
        }
    }
  }

}

//-----------------------------------------------------------------------------
void SurfaceDistribution::defineSurfaceFunctions(Mesh& mesh, 
    Mesh& mesh_org,
    std::vector<MeshFunction<double>* >& surf_mesh_funcs, 
    std::vector<MeshFunction<double>* >& velo_mesh_funcs,
    std::vector<MeshFunction<double>* >& surf_mesh_funcs_old,
    std::vector<MeshFunction<double>* >& velo_mesh_funcs_old,
    double intervals[],
    std::map<dolfin::size_t,EdgeVertex>::iterator& MapIterator, 
    real surf_points[],
    real velopoints[],
    real diff_vu[], 
    real diff_wu[], 
    real diff_vu_velo[], 
    real diff_wu_velo[], 
    real s, 
    real u, 
    MeshFunction<real>& vertex_s, 
    MeshFunction<real>& vertex_u,	 
    MeshFunction<real>& vertex_l,	 
    Function& boolbc)
{
  BoundaryMesh ib;
  ib.init_local(mesh);
  Cell c(mesh, 0);
  size_t local_dim = c.num_entities(0);
  real l = 0.0;
  real value = 0.0;
  size_t number = 1;
  size_t gi=0;
//  MeshFunction<dolfin::size_t>* vertex_map = ib.data().meshFunction("vertex map");  
  Point ppv, ppw, a; 
  for (int i = 0; i < NO_SAMPLES; ++i) {

    int m = i+NO_SAMPLES;
    for (int j = 0; j < DIM; ++j){
      surf_mesh_funcs.push_back(new MeshFunction<double>(mesh, 0));
      velo_mesh_funcs.push_back(new MeshFunction<double>(mesh, 0));
      *surf_mesh_funcs[DIM*((m )%NO_SAMPLES)+j] = 0.0;
      *velo_mesh_funcs[DIM*((m )%NO_SAMPLES)+j] = 0.0;
      for (VertexIterator vertex(ib); !vertex.end(); ++vertex){
//        Vertex vb(mesh,  vertex_map->get(vertex->index()));
//        gi=(mesh.distdata().get_global(vb.index(),0));
        Vertex vb(mesh, ib.vertex_index(*vertex));
	gi = vb.global_index();
        boolbc.vector().get(&value, number,&gi);

        if(value > 0.0){
          if(!mesh.distdata()[0].is_ghost(vb.index())){
            MapIterator = vertex_tree.find(vb.index());

            if (MapIterator == vertex_tree.end()){
              //error("Vertices on boundary has no mapping! Check SurfaceDistribution.cpp");
            }  
            else{
              for(int c =0;c<DIM;++c){
                surf_points[c]= 0.0;
                velopoints[c]=0.0;
              }

              for(int counter =0;counter<DIM;counter++){	
                if(counter == 0){
                  Vertex vl(mesh_org, (MapIterator->second).v1);
                  for (int q = 0; q < DIM; q++)
                    points[(counter)*DIM+q] = vl.x()[q];
                  surf_points[counter] = (*surf_mesh_funcs_old[DIM*((m  )%NO_SAMPLES)+j])(vl.index());
                  velopoints[counter] = (*velo_mesh_funcs_old[DIM*((m  )%NO_SAMPLES)+j])(vl.index());
                }

                else if(counter == 1){
                  Vertex vl(mesh_org, (MapIterator->second).v2);
                  for (int q = 0; q < DIM; q++)
                    points[(counter)*DIM+q] = vl.x()[q];
                  surf_points[counter] = (*surf_mesh_funcs_old[DIM*((m  )%NO_SAMPLES)+j])(vl.index());
                  velopoints[counter] = (*velo_mesh_funcs_old[DIM*((m  )%NO_SAMPLES)+j])(vl.index());
                }

                else if(counter == 2){
                  Vertex vl(mesh_org, (MapIterator->second).v3);
                  for (int q = 0; q < DIM; q++)
                    points[(counter)*DIM+q] = vl.x()[q];
                  surf_points[counter] = (*surf_mesh_funcs_old[DIM*((m  )%NO_SAMPLES)+j])(vl.index());
                  velopoints[counter] = (*velo_mesh_funcs_old[DIM*((m  )%NO_SAMPLES)+j])(vl.index());
                }
              }

              diff_vu[j] = (surf_points[DIM-2]-surf_points[0]);
              diff_wu[j] = (surf_points[DIM-1]-surf_points[0]);
              diff_vu_velo[j] = (velopoints[DIM-2]-velopoints[0]);
              diff_wu_velo[j] = (velopoints[DIM-1]-velopoints[0]);

              for (int k=0;k<DIM; k++){
                ppv[k] = (points[k+DIM]-points[k]);
                ppw[k] = (points[k+2*DIM]-points[k]);
              }
              a = ppw.cross(ppv);
              real anorm = a.norm();
              for (int g=0;g<DIM; g++){
                a[g] = a[g]/anorm;
              }
              s = vertex_s(vb.index());
              u = vertex_u(vb.index());
              l = vertex_l(vb.index());
              Vertex vl(mesh_org, (MapIterator->second).v1);
              (*(surf_mesh_funcs[DIM*(m%NO_SAMPLES)+j]))(vb.index()) = surf_points[0]+l*a[j]+s*diff_vu[j]+u*diff_wu[j];
              (*(velo_mesh_funcs[DIM*(m%NO_SAMPLES)+j]))(vb.index()) = velopoints[0]+l*a[j]+s*diff_vu_velo[j]+u*diff_wu_velo[j];
            }
          }
        }
      }
    }
  }

}
//-----------------------------------------------------------------------------
void SurfaceDistribution::BoundaryBC(Form& fform, Mesh& mesh, Function& markbc, size_t indices[]){


  BoundaryMesh bm(mesh);
  Cell c(mesh, 0);
  size_t local_dim = c.num_entities(0);

  if(bm.num_cells()){
    real *XX_block = new real[(fform.dofmaps())[0]->num_facet_dofs()]; 
    size_t *id  = new size_t[(fform.dofmaps())[0]->num_facet_dofs()];
    size_t *facet_dofs = new size_t[(fform.dofmaps())[0]->num_facet_dofs()];
    size_t *cell_dofs = new size_t[local_dim];

//    MeshFunction<dolfin::size_t>* cell_map = bm.data().meshFunction("cell map");  
    for (CellIterator facet(bm); !facet.end(); ++facet) {
//      Facet fc(mesh, cell_map->get((*facet).index()));//local index on the mesh
      Facet fc(mesh, bm.facet_index(*facet));
      Cell cell(mesh, fc.entities(mesh.topology().dim())[0]);
      size_t local_facet = cell.index(fc);      //local facet index 0,1,2,4 
      UFCCell ufc_cell(cell);
      ufc_cell.update(cell); // TODO: before ufc_cell.update(cell,mesh.distdata())
      (fform.dofmaps())[0]->tabulate_dofs(cell_dofs, ufc_cell, cell.index());
      (fform.dofmaps())[0]->tabulate_facet_dofs(facet_dofs, local_facet);
      int jj = 0;
      for (size_t i = 0; i < (fform.dofmaps())[0]->num_facet_dofs(); i++)
      {
        size_t dof = cell_dofs[facet_dofs[i]];
        XX_block[jj] = 1.0;
        id[jj++] = dof;
      }
      markbc.vector().set(XX_block, jj, id);
    }
    delete[] cell_dofs;

    delete[] XX_block;
    delete[] id;
    delete[] facet_dofs;

  }
  markbc.vector().apply();
}
//-----------------------------------------------------------------------------
void SurfaceDistribution::findSurface(Mesh& mesh_org, 
    BoundaryMesh& bmesh,
    Mesh& mesh, 
    BoundaryMesh& boundary_mesh, 
    real gmarg, 
    std::vector<dolfin::size_t>::iterator& Iter,
    Function& boolbc,
    Function& testsurface,
    MeshFunction<dolfin::size_t>& sub_domains_nodes_org,
    real& z_outflow_total)
{
  real ivalue = real(INFLOW_BOUNDARY);
  real ovalue = real(OUTFLOW_BOUNDARY);
  real wvalue = real(WALL_BOUNDARY);
  real wovalue = real(WALL_OUTFLOW_BOUNDARY);
//  MeshFunction<dolfin::size_t>* vertex_map_org = bmesh.data().meshFunction("vertex map");
//  MeshFunction<dolfin::size_t>* vertex_map = 0;
//  MeshFunction<dolfin::size_t>* cell_map_org_p = bmesh.data().meshFunction("cell map");
//  MeshFunction<dolfin::size_t>* cell_map_p = 0;

//  MeshFunction<dolfin::size_t>& cell_map_org = *cell_map_org_p;//FIX ME_: double function
//  MeshFunction<dolfin::size_t> cell_map_inv;

  BoundaryMesh ib;
  ib.init(mesh);
//  vertex_map = ib.data().meshFunction("vertex map");   
  real value = 0.0;
  size_t number = 1;
  size_t gi=0;
  dolfin::size_t inflow_counter = 0;
  dolfin::size_t outflow_counter = 0;

  IntersectionDetector detector(mesh_org);
  for (VertexIterator vertex(ib); !vertex.end(); ++vertex)
  {
//    Vertex vb(mesh,  vertex_map->get(vertex->index()));
//    gi=(mesh.distdata().get_global(vb.index(),0));
    Vertex vb(mesh, ib.vertex_index(*vertex));
    gi = vb.global_index();
    boolbc.vector().get(&value, number,&gi);

    if(value > 0.0)
    {
      Point pref;

      if(!mesh.distdata()[0].is_ghost(vb.index()) )
      {
        for (int m = 0; m < DIM; m++)
          pref[m]=vb.x()[m];

        bool found = false;

        for(int ii = -1; ii <= 1; ii++)
        {
          for(int jj = -1; jj <= 1; jj++)
          {
            for(int kk = -1; kk <= 1; kk++)
            {
              Point p(pref[0] + gmarg*ii, pref[1] + gmarg*jj, pref[2] + gmarg*kk);
              std::vector<dolfin::size_t> cells;  
              detector.overlap(p, cells);
              if(!found)
              {
                if(cells.size()>0)
                {

                  for ( Iter =cells.begin( ) ; Iter !=cells.end( ) ; Iter++ )
                  {

                    {
                      inflow_counter = 0;
                      outflow_counter = 0;
                      Cell c(mesh_org, *Iter);

                      for (VertexIterator vl(c); !vl.end();++vl){
                        Vertex vx(mesh_org, vl->index());
                        if(sub_domains_nodes_org(vx) == INFLOW_BOUNDARY){
                          inflow_counter+=1;
                        }
                        else if(sub_domains_nodes_org(vx) == OUTFLOW_BOUNDARY){
                          outflow_counter+=1;
                        }

                      }
                      if(inflow_counter==3)
                        testsurface.vector().set(&ivalue, number,&gi); 
                      else if(outflow_counter>1)
                        testsurface.vector().set(&ovalue, number,&gi);
                    }
                  }
                }
              }
            }
          }
        }
      }
    }
  }




}
