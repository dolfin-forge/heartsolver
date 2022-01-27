// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.
//
// Modified by 
//   Anders Logg 2005. 
//   Matthias Aechtner 2008
//   Jeannette Spuhler, 2009
//
// First added:  2008
// Last changed: 2017-06-25
//
// A cG(1)cG(1) solver for the incompressible Navier-Stokes equations 
//
//     du/dt + u * grad u - nu * div grad u + grad p = f 
//     div u = 0

#include <fstream> 
#include <iomanip>
#include <stdlib.h>
#include <sys/time.h>
#include <dolfin/mesh/entities/Face.h>
#include <dolfin/fem/DirichletBC.h>
#include <dolfin/mesh/BoundaryMesh.h>
#include <dolfin/mesh/entities/Vertex.h>
#include <dolfin/mesh/entities/Cell.h>
//#include <ErrorEstimate.h>
#include <init.h>
#include <util.h>
#include "UniParameters.h" //Frida, for writing fixed time step to paramters file and reading it upon restart from chkp //TODO 

#include "BF.h"
#include "Heart_Solver.h" // child of ALE solver and grandchild of TimeDependentPDE 
#include "Heart_Deformer.h" // calculates the new position of boundary nodes
#include "heart.h" // contains all the parameters //TODO move to data file
#include "SurfaceDistribution.h"
#include "InflowProfile.h"

#include "leaflet_motion_v0.h"  

char DATA_DIR[256] = "/home/joelkro/repos/heart/heartsolver/patient_directory/v0/"; 
// char UMU_DATA_DIR[256];  

using namespace dolfin;
using namespace unicorn;

void alesolve(Mesh& mesh, Checkpoint& chkp, long& w_limit, 
    timeval& s_time, Mesh* structure_mesh)

{
  if(dolfin::MPI::rank() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

  /////////////////////////////////////////////////////////////////////////////
  // Define the heart (geometry)  
  /////////////////////////////////////////////////////////////////////////////

  BoundaryMesh boundary_mesh(mesh, BoundaryMesh::Type::exterior);
  
  MeshValues<std::size_t, Facet, 1> sub_domains_facets(mesh, 0);
  MeshValues<std::size_t, Vertex, 1> sub_domains_nodes(mesh, 0);
  
  std::vector<MeshValues<double, Vertex, 1> > surf_mesh_funcs_dist; //  std::vector<MeshFunction<double>* > surf_mesh_funcs_dist;
  std::vector<MeshValues<double, Vertex, 1> > velo_mesh_funcs_dist;
  std::vector<MeshValues<double, Vertex, 1> > surf_mesh_funcs_dist_new;
  std::vector<MeshValues<double, Vertex, 1>> velo_mesh_funcs_dist_new;
  
  std::size_t fix_point;
  std::size_t fix_point_core;

  // Define time dependent opening of the mitral valve
  // TODO: update when the simulation is restarted from a checkpoint?
  // TODO: automatic calculation of axes
  // TODO: axes not used right now
  real ic_axis_center[3]  = {0.0, 0.0, 0.0}; 
  real ic_axis_length     = longAxisMax();   
  real ic_axis_dir[3]     = {-0.863007029219516, 0.0, -0.503989275308356};
  real short_axis_dir[3]  = {-0.503989275308356, 0.0, 0.863007029219516};
  real cos_alpha          = ic_axis_dir[2]; // Assuming the mitral valve opening
  real sin_alpha          = ic_axis_dir[0]; // is in the xz-plane, where global z is
                                            // the local x, and global x is the
                                            // local y. alpha is the angle
                                            // between the ic_axis and the local
                                            // x axis (describes the rotation of
                                            // the ellipse) 

  // Create anterior and posterior leaflets of the mitral valve 
  Leaflet anterior_leaflet(
      ic_axis_center, 
      &ic_axis_length, 
      &anteriorLeafletShortAxisLength,
      short_axis_ant_max,
      &cos_alpha, 
      &sin_alpha);
  Leaflet posterior_leaflet(
      ic_axis_center, 
      &ic_axis_length,
      &posteriorLeafletShortAxisLength, 
      short_axis_post_max,
      &cos_alpha, 
      &sin_alpha);

 
  if(dolfin::MPI::rank() == 0)
  {
    // Test implementation of leaflet short axis length TODO: remove
    double time_init    = 0.3906;                                                  
    double time_final   = 0.8301;                                                            
    int n_test          = 49;                                                                   
    double delta_test   = (time_final - time_init) / (n_test - 1);
    
    FILE *fp;
    fp = fopen("leaflets.txt", "wb");

    double t_test_curr = time_init;
    for(int k = 0; k < n_test; k++)
    {
      fprintf(fp, "%.6e %.6e %.6e\n",
        t_test_curr,
        anteriorLeafletShortAxisLength(t_test_curr), 
        posteriorLeafletShortAxisLength(t_test_curr));

        t_test_curr += delta_test;
    }

    fclose(fp);
  }

  // Create the mitral valve from the two (elliptic) leaflets 
  MitralValve mitral_valve(
      anterior_leaflet, 
      posterior_leaflet, 
      0.0,
      ic_axis_center, 
      &ic_axis_dir[0],
      &short_axis_dir[0],
      mesh);

  //to measure 
  std::size_t mitral_point;
  std::size_t mitral_point_core;	

  //TODO: as in remote repo, rm Coefficient map and add sync
  Function boolbc(mesh);
  CoefficientMap coeffmap;
  Form* fform = BilinearForm::create<BF>(mesh, coeffmap);//BF is a arbitrary form to define the right dimension for the pressure


  //testsurface sets a value to the vertex according to which domain the vertex belongs to
  Function testsurface(mesh);
  //Vector testsurfacevec;
  //testsurface.init(mesh, testsurfacevec, *fform, 0);
  //testsurface.sync();
  Function backup(mesh);
  //Vector backupvec;
  //backup.init(mesh, backupvec, *fform, 0);
  //backup.sync();

  //TODO: Function solidvertices?

  real centrum[DIM];
  for(int i = 0;i<DIM; i++)
    centrum[i]= 0.0;


  // Define time step
  real hminlocal, hmin;
  getMinimumCellSize(mesh,hminlocal);
  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);  

  MPI_Allreduce(&hminlocal, &hmin, 1, MPI_DOUBLE,MPI_MIN, dolfin::MPI::DOLFIN_COMM);
  
  if(dolfin::MPI::rank() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

  message("hmin is %g", hmin);
  


  MeshValues<std::size_t, Cell, 1> cellfunction(mesh, 2); //TODO: review 2

  SurfaceDistribution surfdis(mesh, surf_mesh_funcs_dist, velo_mesh_funcs_dist, sub_domains_facets, sub_domains_nodes, fix_point,fix_point_core, boolbc, *fform, testsurface, centrum, mitral_point,mitral_point_core, backup, hmin);
  
  if (dolfin::MPI::rank() == 0)
  {
    message("fix_point %d", fix_point);
    message("fix_point_core %d", fix_point_core);
    message("mitral_point %d", mitral_point);
    message("mitral_point_core %d", mitral_point_core);
    message("centrum %g", centrum[0]);
    message("centrum %g", centrum[1]);
    message("centrum %g", centrum[2]);
  }

  File surface_file("surface.bin");
  surface_file<<testsurface;
  File boolbc_file("boundary.bin");
  boolbc_file<<boolbc;


  std::stringstream surf_file_name;
  std::stringstream velo_file_name;

  surf_file_name<< "surf_nodes_mesh_func.bin";
  velo_file_name<< "velo_nodes_mesh_func.bin";
  File surfbin(surf_file_name.str());
  File velobin(velo_file_name.str());
  for (int i = 0; i < NO_SAMPLES; ++i) {
    int m = i+NO_SAMPLES;
    for (int j = 0; j < DIM; ++j) {
      std::stringstream buf_osstr;
      int k = (i)*DIM+j;

      surfbin << (surf_mesh_funcs_dist[k]);
      velobin << (velo_mesh_funcs_dist[k]);
    }

  }
  
  getMinimumCellSize(mesh,hminlocal);
  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);  

  MPI_Allreduce(&hminlocal, &hmin, 1, MPI_DOUBLE,MPI_MIN, dolfin::MPI::DOLFIN_COMM);

  //TODO: implement FSI, wip 
  MeshValues<bool, Cell, 1> solid_cells(mesh);
  if (existRegionFile) 
  {
    message("Region file exists");
    idetector = new IntersectionDetector(*structure_mesh);
    std::vector< size_t> overlap_cells;
    Point mp;
    bool bfnd = false;

    for( CellIterator c(mesh); !c.end(); ++c){
      mp = *c.midpoint();        
      idetector->overlap(mp, overlap_cells);
      for(int i=0; i < overlap_cells.size(); i++)
      {	
        Cell testcell(*structure_mesh, overlap_cells[i]); // TODO: ask! wrong index??
        if (structure_mesh->type().intersects(testcell,mp))
        {
            bfnd = true;
            bfnd_s=1;
            dolfin::uint bfnd_s=1;
            
            break;
        }			
      }
      solid_cells(*c) = bfnd;
    }
  }
  else
  {
    message("Solid mesh is missing");
  }

  if (dolfin::MPI::rank() == 0)
    message("fix point set in main %d", fix_point);

  /////////////////////////////////////////////////////////////////////////////
  // Set initial and boundary conditions 
  ///////////////////////////////////////////////////////////////////////////// 

  Function f(mesh); // Source function
  f = 0.0;
  // Boundary conditions for momentum equation 
  MBC_Function bcf_mom_wall(mesh);
  MBC_Function bcf_mom_in(mesh);

  // Boundary condition for continuity equation 
  Function bcf_con(mesh); //0.0
  bcf_con = 0.0;
  // Inflow profile over the mitral valve, theta and phi are arbitrary 
  // and adjusted during the simulation such that the inflow is 
  // perpendicular to the inflow area (averaged)
  real theta_inflow = 160.0;
  real phi_inflow = 60.0;
  real mass_flow_rate_inflow = 10.0;
  
  InflowProfile bcf_mom_inflow(
      mesh, 
      theta_inflow, 
      phi_inflow, 
      mass_flow_rate_inflow, 
      &mitral_valve);

  

  // Load the boundary marker for the sub domains: inflow, outflow, wall
  dolfin_debug("sub domains assigned");
  
  //TODO: add real BC
  
  /*
  // Momentum equation (systole)
  DirichletBC bc_mom_sys_wall(bcf_mom_wall, sub_domains_facets, WALL_BOUNDARY);
  DirichletBC bc_mom_sys_inflow(bcf_mom_in, sub_domains_facets, INFLOW_BOUNDARY);

  // Continuity equation (systole)
  DirichletBC bc_con_sys_outflow(bcf_con, sub_domains_facets, OUTFLOW_BOUNDARY);

  // Momentum equation (diastole)
   DirichletBC bc_mom_dia_wall(bcf_mom_wall, sub_domains_facets, WALL_BOUNDARY);
 //DirichletBC bc_mom_dia_wall(bcf_mom_inflow, sub_domains_facets, WALL_BOUNDARY); //TODO: use this one to check all boundary facets for inflow
  // and not only bc_mom_dia_inflow. Currently not pushed to std::vector of BC
  DirichletBC bc_mom_dia_outflow(bcf_mom_in, sub_domains_facets, OUTFLOW_BOUNDARY); 
  DirichletBC bc_mom_dia_inflow(bcf_mom_inflow, sub_domains_facets, INFLOW_BOUNDARY);
 
  // Continuity equation (diastole)
  DirichletBC bc_con_dia_inflow(bcf_con, mesh, mitral_valve);
  // DirichletBC bc_con_dia_inflow(bcf_con, sub_domains_facets, INFLOW_BOUNDARY);

  // BC for isovolumetric phase not created in this version. 
  // Thus 2 could be enough instead of 3
  std::vector<BoundaryCondition*> bc_mom[3]; 
  std::vector<BoundaryCondition*> bc_con[3];

  // BC for Systole
  bc_mom[CONTRACTION_PHASE].push_back(&bc_mom_sys_wall);
  bc_mom[CONTRACTION_PHASE].push_back(&bc_mom_sys_inflow);
  bc_con[CONTRACTION_PHASE].push_back(&bc_con_sys_outflow);

  // BC for Diastole
  bc_mom[EXPANSION_PHASE].push_back(&bc_mom_dia_wall);     
  bc_mom[EXPANSION_PHASE].push_back(&bc_mom_dia_outflow);  
  bc_mom[EXPANSION_PHASE].push_back(&bc_mom_dia_inflow);   
  bc_con[EXPANSION_PHASE].push_back(&bc_con_dia_inflow);   
  */
  std::vector<BoundaryCondition*> bc_mom; 
  bc_mom.push_back(new SlipBC(mesh,ElasticSmoother::DirichletBoundary()));
  std::vector<BoundaryCondition*> bc_con;
  bc_con.push_back(new SlipBC(mesh,ElasticSmoother::DirichletBoundary()));

  /////////////////////////////////////////////////////////////////////////////

  //-----------------------------------------------------------------------------------------------------------------------
  //Define the functions for the movement of the boundary (position and velocity for the vertices at the time points
  Mesh fake(mesh); 
  Heart_Deformer heart_def(fake, surf_mesh_funcs_dist, velo_mesh_funcs_dist);
  std::vector<Function*> testmesh;
  std::vector<Function *>func;
  std::vector<Vector*> testvec;

  std::vector<Function*> testmeshNEW;
  std::vector<Function *>funcNEW;
  std::vector<Vector*> testvecNEW;

  for (int l = 0; l<DIM; l++){
    testmesh.push_back(new Function(mesh)); 
    /*testvec.push_back(new Vector);
    testmesh[l]->init(fake, *testvec[l], *fform, 0);
    testmesh[l]->vector().zero();
    testmesh[l]->sync();*/
  }

  for (int l = 0; l<DIM+1; l++){
    /*testmeshNEW.push_back(new Function(mesh)); 
    testvecNEW.push_back(new Vector);
    testmeshNEW[l]->init(fake, *testvecNEW[l], *fform, 0);
    testmeshNEW[l]->vector().zero();
    testmeshNEW[l]->sync();*/
  }

  real value = 0.0;
  std::size_t number = 1;
  std::size_t gi=0;
  std::size_t gi_neighbor; 
  real vertexvalue = 0.0;
  real vertexnumber = 0.0;
  for (int i = 0; i < NO_SAMPLES; ++i) {
    for (int j = 0; j < DIM; ++j) {
      surf_mesh_funcs_dist_new.push_back(MeshValues<double, Vertex, 1>(fake, 0) );
      velo_mesh_funcs_dist_new.push_back(MeshValues<double, Vertex, 1>(fake, 0) );
    }
  }

  MeshValues<std::size_t,Vertex,0> colors(fake,0);
  //colors.init(fake,fake.topology().dim());
  colors=dolfin::MPI::rank();
  double intervals[NO_SAMPLES];

  for (int i = 0; i < NO_SAMPLES; ++i)
    intervals[i] = (sample_times[i+1] - sample_times[i])/1000.0;
  for(int k = 0; k<NO_SAMPLES; k++){
    heart_def.Mupdate(sample_times[k]*0.001, boolbc, testmesh);
    for (int l = 0; l<DIM+1; l++){
      testmeshNEW[l]->vector().zero();
    }
    for (VertexIterator vertex(fake); !vertex.end(); ++vertex){
      {
        gi=(fake.distdata()[0].get_global(vertex->index()));
        testsurface.vector().get(&value, number,&gi);
        if(value>0.0)
        {
          for (VertexIterator v(*vertex); !v.end(); ++v){
            gi_neighbor=(fake.distdata()[0].get_global(v->index()));
            boolbc.vector().get(&value, number,&gi_neighbor);
            if(value){
              real num_value = 1.0; 
              testmeshNEW[DIM]->vector().add(&num_value, number,&gi);
              for (int i = 0; i < DIM; i++)
                testmeshNEW[i]->vector().add(&v->x()[i], number,&gi);
            }
          }
        }
      }
    }


    for (int l = 0; l<DIM+1; l++){
      testmeshNEW[l]->vector().apply();
      testmeshNEW[l]->sync();
    }

    for (VertexIterator v(fake); !v.end(); ++v){
      Vertex vertex(fake,  v->index());
      gi=(fake.distdata()[0].get_global(vertex.index()));
      testsurface.vector().get(&value, number,&gi);
      if (!fake.distdata()[DIM].is_ghost(vertex.index())) 
      {
        testmeshNEW[DIM]->vector().get(&vertexnumber, number,&gi);
        for (int i = 0; i < DIM; ++i) {
          testmeshNEW[i]->vector().get(&vertexvalue, number,&gi);
          vertex.x()[i] = vertexvalue/vertexnumber;
          testmeshNEW[i]->vector().set(&vertex.x()[i], number,&gi);
        }
      }
    }

    for (int l = 0; l<DIM; l++){
      testmeshNEW[l]->vector().apply();
      testmeshNEW[l]->sync();
    }  

    for (VertexIterator v(fake); !v.end(); ++v){
      Vertex vertex(fake,  v->index());
      gi=(fake.distdata()[0].get_global(vertex.index()));
      boolbc.vector().get(&value, number,&gi);
      if(value){
        if((fake.distdata()[DIM].is_ghost(vertex.index()))){
          for (int i = 0; i < DIM; ++i) {
            testmeshNEW[i]->vector().get(&vertexvalue, number,&gi);
            vertex.x()[i] = vertexvalue;
          }
        }
      }
    }


    int m = k+NO_SAMPLES;
    if (k==0){
      for (int j = 0; j < DIM; ++j){
        for (VertexIterator vertex(fake); !vertex.end(); ++vertex) {
          gi=(fake.distdata()[0].get_global(vertex->index()));
          boolbc.vector().get(&value, number,&gi);
          if(value){
            (surf_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j])(*vertex) = scale*surf_mesh_funcs_dist[DIM*((m)%NO_SAMPLES)+j](vertex->index());
          }
          else
            (surf_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j])(*vertex) = 0.0;
        }
      }
    }

    for (int j = 0; j < DIM; ++j){
      for (VertexIterator vertex(fake); !vertex.end(); ++vertex) {
        gi=(fake.distdata()[0].get_global(vertex->index()));
        boolbc.vector().get(&value, number,&gi);
        if(value){
          testmeshNEW[j]->vector().get(&vertexvalue, number,&gi);
          (surf_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j])(*vertex) = scale*vertexvalue;
        }
        else
          (surf_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j])(*vertex) = 0.0;
      }
    }
  }
  for(int k = 0; k<NO_SAMPLES; k++){
    int m = k+NO_SAMPLES;
    double mmm1 = 1/intervals[(m-1)%NO_SAMPLES];
    double mp1m = 1/intervals[m%NO_SAMPLES];

    for (int j = 0; j < DIM; ++j) {
      velo_mesh_funcs_dist_new.push_back(MeshValues<double, Vertex,1>(fake, 0));
      for (VertexIterator vertex(fake); !vertex.end(); ++vertex) {
        ((velo_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j]))(*vertex) = 0.5
          * (  (mmm1 - mp1m) * ((surf_mesh_funcs_dist_new[DIM*((m  )%NO_SAMPLES)+j]))(*vertex)
              + (-mmm1)       * ((surf_mesh_funcs_dist_new[DIM*((m-1)%NO_SAMPLES)+j]))(*vertex)
              + (mp1m)        * ((surf_mesh_funcs_dist_new[DIM*((m+1)%NO_SAMPLES)+j]))(*vertex));
      }
    }


  }
  Heart_Deformer heart_def_new(mesh, surf_mesh_funcs_dist_new, velo_mesh_funcs_dist_new);
  //-----------------------------------------------------------------------------------------------------------------------
  Function U;
  Function U0(mesh);
  U0 = 0.0;

  real l = 1.0;
  while (floor((hmin)*l)<1.0){
    l=l*10;
  }

  real time_step_size=1.0/l;
  const real T = sample_times[NO_SAMPLES]*0.001;  // time for one cycle in seconds

  // Fixed time step
  // Write initial time step to file to be able to read it at restart from chkp (Frida) 
  if(!chkp.time()!=0.0)
  {
     if(dolfin::MPI::rank() == 0)
     {
       message("adding fixed time step to parameters file");
       FILE *fp;
       fp = fopen("../parameters", "a");
       fprintf(fp, "%.6f time_step\n", time_step_size);
       fclose(fp);
     }
  }
  else 
  {
    message("reading fixed time step from parameters file");
    UniParameters::parse_time_step("../parameters", time_step_size); 
  }

  message("timestep: %f, final T %f", time_step_size, T);  

  Heart_Solver pde(
      U, 
      U0,
      mesh, 
      bc_mom, 
      bc_con, 
      f, 
      BLOOD_VISCOSITY,
      BLOOD_DENSITY,
      time_step_size, 
      T*double(NO_CYCLES), 
      heart_def_new,
      bcf_mom_wall, 
      bcf_mom_in,
      boundary_mesh, 
      sub_domains_nodes, 
      fix_point,
      fix_point_core, 
      boolbc, 
      testsurface, 
      centrum, 
      chkp,
      mass_flow_rate_inflow,
      sub_domains_facets, 
      mitral_point,
      mitral_point_core, 
      phi_inflow, 
      theta_inflow,
      bcf_mom_inflow, 
      mitral_valve); 

  dolfin_set("PDE reassemble matrix",true);  
  // and GO!
  pde.solve(U,U0);

}

int main(int argc, char* argv[])
{
  
  // Setup DOLFIN
  dolfin_init(argc, argv); 

  // Wait for surface data file to be written by master process
  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);
  
  timeval s_time;
  gettimeofday(&s_time, NULL);
  Checkpoint chkp;
  int iter = 0;
  long w_limit = 0;
  dolfin_set("Mesh read in serial", false);

  Mesh mesh;
  Mesh* structure_mesh;
  unicorn_init(argc, argv, mesh, chkp, w_limit, iter, structure_mesh);

  const std::string output_format = dolfin_get<std::string>("output_format");  
  
  if(output_format == "vtk")
    dolfin_set("solution file name","solution.pvd");
  else if(output_format == "binary")
    dolfin_set("solution file name","solution.bin"); 

  unicorn_solve(mesh, chkp, w_limit, s_time, iter, 0, 0, &alesolve);

  dolfin_finalize();
  return 0;
}
