// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.
//
// Modified by 
//   Anders Logg 2005. 
//   Matthias Aechtner 2008
//   Jeannette Spuhler, 2009
//   Samuel Eriksson Lidbrink & Ludvig Lindström 2021
//
// First added:  2008
// Last changed: 2021-03-08
//
// A cG(1)cG(1) solver for the incompressible Navier-Stokes equations 
//
//     du/dt + u * grad u - nu * div grad u + grad p = f 
//     div u = 0

#include <fstream> 
#include <iomanip>
#include <stdlib.h>
#include <sys/time.h>
#include <dolfin/mesh/Face.h>
#include <dolfin/fem/DirichletBC.h>
#include <dolfin/mesh/BoundaryMesh.h>
#include <dolfin/mesh/Vertex.h>
#include <dolfin/mesh/Cell.h>
#include <NodeNormal.h>
#include <ErrorEstimate.h>
#include <init.h>
#include "/cfs/klemming/home/j/joelkro/Private/old/repos/heartsolver/include/util.h" // To avoid conflicts with Dolfin's util.h
#include "UniParameters.h" //Frida, for writing fixed time step to paramters file and reading it upon restart from chkp //TODO 

#include "BF.h"
#include "Heart_Solver.h" // child of ALE solver and grandchild of TimeDependentPDE 
#include "Heart_Deformer.h" // calculates the new position of boundary nodes
#include "heart.h" // contains all the parameters //TODO move to data file
#include "SurfaceDistribution.h"
#include "InflowProfile.h"

#include "leaflet_motion_v0.h"  

char DATA_DIR[256] = "/cfs/klemming/home/j/joelkro/Private/old/repos/heartsolver/patient_directory/mv-pm-collars/";
// char UMU_DATA_DIR[256];  

using namespace dolfin;
using namespace unicorn;

void alesolve(Mesh& mesh, Checkpoint& chkp, long& w_limit, 
    timeval& s_time, Mesh* solid_mesh, Mesh* porous_mesh, Mesh* papillary_mesh)

{
  if(dolfin::MPI::processNumber() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

  real viscosity = dolfin_get("mu_f");
  real shear_modulus = dolfin_get("mu_s");
  real density_f = dolfin_get("rho_f");
  real density_s = dolfin_get("rho_s");
  real K_inv = dolfin_get("K_inv");

  /////////////////////////////////////////////////////////////////////////////
  // Define the heart (geometry)  
  /////////////////////////////////////////////////////////////////////////////

  BoundaryMesh boundary_mesh;
  boundary_mesh.init(mesh);
  
  MeshFunction<dolfin::uint> sub_domains_facets(mesh, 2);
  sub_domains_facets=0;
  MeshFunction<dolfin::uint> sub_domains_nodes(mesh, 0);
  sub_domains_nodes = 0;
  
  std::vector<MeshFunction<double>* > surf_mesh_funcs_dist;
  std::vector<MeshFunction<double>* > velo_mesh_funcs_dist;
  std::vector<MeshFunction<double>* > surf_mesh_funcs_dist_new;
  std::vector<MeshFunction<double>* > velo_mesh_funcs_dist_new;
  
  dolfin::uint fix_point;
  dolfin::uint fix_point_core;

  // Define time dependent opening of the mitral valve
  // TODO: update when the simulation is restarted from a checkpoint?
  // TODO: automatic calculation of axes
  // TODO: axes not used right now
  real ic_axis_center[3]  = {0.0, 0.0, 0.0}; 
  real ic_axis_length     = icAxisLength();   
  real ic_axis_dir[3]     = {-0.863007029219516, 0.0, -0.503989275308356};
  real short_axis_dir[3]  = {-0.503989275308356, 0.0, 0.863007029219516};
  real cos_alpha          = ic_axis_dir[2]; // Assuming the mitral valve opening
  real sin_alpha          = ic_axis_dir[0]; // is in the xz-plane, where global z is
                                            // the local x, and global x is the
                                            // local y. alpha is the angle
                                            // between the ic_axis and the local
                                            // x axis (describes the rotation of
                                            // the ellipse) 
  bool mitraclip          = false;          // TODO: Make this a setting in a settings file
  real clip_pos           = 1.0;            // Set on the far right edge of the mitral valve to simulate clipless
  real clip_width         = 0.0;            // Width 0 to simulate clipless
  real scale_anterior     = 1.0;            // Scale 1 to simulate clipless
  real scale_posterior    = 1.0;            // Scale 1 to simulate clipless
  if(mitraclip)
  {
    clip_pos              = -0.4;          // In relative scale from center (+1 is the right hand edge, -1 is left hand edge)
    clip_width            = 0.05;         // In dm
    scale_anterior        = 0.2022;       // From Matlab code; scale of the left side of the clip based on length of the leaflet
    scale_posterior       = 0.2839;
  }

  real left_papillary_muscle_point[3] = {-0.150706,0.586878,0.0699294};
  real right_papillary_muscle_point[3] = {0.0931401,0.5906,0.118699};


  // Create anterior and posterior leaflets of the mitral valve 
  Leaflet anterior_leaflet(
      ic_axis_center, 
      &ic_axis_length, 
      &anteriorLeafletShortAxisLength,
      short_axis_ant_max,
      cos_alpha, 
      sin_alpha,
      clip_pos,
      clip_width,
      scale_anterior);
  Leaflet posterior_leaflet(
      ic_axis_center, 
      &ic_axis_length,
      &posteriorLeafletShortAxisLength, 
      short_axis_post_max,
      cos_alpha, 
      sin_alpha,
      clip_pos,
      clip_width,
      scale_posterior);

 
  if(dolfin::MPI::processNumber() == 0)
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
  dolfin::uint mitral_point;
  dolfin::uint mitral_point_core;	

  //boolbc has the same dimension as the pressure and set a vertex to 1.0 if it is on the boundary
  Function boolbc;
  Form* fform = new BFBilinearForm();//BF is a arbitrary form to define the right dimension for the pressure
  Vector mf;
  boolbc.init(mesh, mf, *fform, 0);
  boolbc.sync_ghosts();

  //testsurface sets a value to the vertex according to which domain the vertex belongs to
  Function testsurface;
  Vector testsurfacevec;
  testsurface.init(mesh, testsurfacevec, *fform, 0);
  testsurface.sync_ghosts();

  // to mark solid vertices
  Function solidvertices;
  Vector solidverticesvec;
  solidvertices.init(mesh, solidverticesvec, *fform, 0);
  solidvertices.sync_ghosts();
  solidvertices.vector().zero();

  // to mark porous vertices, used in the Navier-Stokes-Brinkman equations
  Function porousvertices;
  Vector porousverticesvec;
  porousvertices.init(mesh, porousverticesvec, *fform, 0);
  porousvertices.sync_ghosts();
  porousvertices.vector().zero();

  // to mark papillary muscle vertices. These are also solid, but have different stiffness than other solids (i.e. leaflets)
  Function papillaryvertices;
  Vector papillaryverticesvec;
  papillaryvertices.init(mesh, papillaryverticesvec, *fform, 0);
  papillaryvertices.sync_ghosts();
  papillaryvertices.vector().zero();

  // TODO: Write a comment explaining this
  Function backup;
  Vector backupvec;
  backup.init(mesh, backupvec, *fform, 0);
  backup.sync_ghosts();

  real centrum[DIM];
  for(int i = 0;i<DIM; i++)
    centrum[i]= 0.0;

  dolfin_set("output destination", "terminal");
  real hminlocal, hmin;
  getMinimumCellSize(mesh,hminlocal);
  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);  

  MPI_Allreduce(&hminlocal, &hmin, 1, MPI_DOUBLE,MPI_MIN, dolfin::MPI::DOLFIN_COMM);
  if(dolfin::MPI::processNumber() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

  message("hmin is %g", hmin);

  /////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////

  // Attempt at defining solid region, copied from heart-valves. Solid includes both leaflets and papillary muscles
  real value = 0.0;
  uint number = 1;
  uint gi = 0;

  MeshFunction<bool> solid_cells(mesh, mesh.topology().dim());
  MeshFunction<bool> solid_vertices(mesh, 0);
  solid_vertices = false;
  bool exist_solid_file = solid_mesh;
  dolfin_set("GTS Tolerance", hmin*1.0e-2);
  dolfin_set("Geometrical Tolerance Triangle", hmin*1.0e-2);

  IntersectionDetector *idetector;

  if (exist_solid_file)
  {
    message("Solid file exists");
    idetector = new IntersectionDetector(*solid_mesh);
  }
  else
  {
    message("Solid file doesn't exist");
  }

  // Defining porous region, just like solid
  MeshFunction<bool> porous_cells(mesh, mesh.topology().dim());
  bool exist_porous_file = porous_mesh;
  IntersectionDetector *idetector_porous;
  if (exist_porous_file)
  {
    message("Porous file exists");
    idetector_porous = new IntersectionDetector(*porous_mesh);
  }

  // Defining papillary muscle region, just like solid
  MeshFunction<bool> papillary_cells(mesh, mesh.topology().dim());
  MeshFunction<bool> papillary_vertices(mesh, 0);
  papillary_vertices = false;
  bool exist_papillary_file = papillary_mesh;
  IntersectionDetector *idetector_papillary;
  if (exist_papillary_file)
  {
    message("Papillary muscle file exists");
    idetector_papillary = new IntersectionDetector(*papillary_mesh);
  }

  /////////////////////////////////////////////////////////////////////////////
  // Re-start the calculation if needed. Necessary information is defined for 
  // movement of the boundary and surface domains
  /////////////////////////////////////////////////////////////////////////////
  
  if(chkp.restart())
  {
    std::ifstream myfile("variables.txt");
    std::string line; 
    int i = 0;
    std::vector<real> savevalue;
    std::vector<real>::iterator it;
    
    if (myfile.is_open())
    {
      while(std::getline(myfile, line)) 
      {
        i++;
        std::stringstream linestream(line);
        getline(linestream, line);
        if(i<3)
          savevalue.push_back(atof(line.c_str()));
        else
          savevalue.push_back(atof(line.c_str()));
      }
    }
    
    it=savevalue.begin();
    fix_point = (int)*it;
    it++;
    fix_point_core = (int)*it;
    it++;
    
    for(int k =0; k<DIM; k++)
    {
      centrum[k]=*it;
      it++;
    }
    
    mitral_point = (int)*it;
    it++;
    mitral_point_core = (int)*it;
    it++;
    
    if (dolfin::MPI::processNumber() == 0)
    {
      message("fix_point %d", fix_point);
      message("fix_point_core %d", fix_point_core);
      message("centrum %g", centrum[0]);
      message("centrum %g", centrum[1]);
      message("centrum %g", centrum[2]);
    }
    for (int i = 0; i < NO_SAMPLES; ++i) 
    {
      for (int j = 0; j < DIM; ++j) 
      {
        surf_mesh_funcs_dist.push_back(new MeshFunction<double>(mesh, 0));
        velo_mesh_funcs_dist.push_back(new MeshFunction<double>(mesh, 0));
      }
    }


    for (int i = 0; i < NO_SAMPLES; ++i) {
      int m = i+NO_SAMPLES;
      MeshFunction<double> movevertes(mesh, 0);
      real value = 0.0;
      dolfin::uint number = 1;
      dolfin::uint gi=0;
      BoundaryMesh ib;
      ib.init(mesh);
      MeshFunction<dolfin::uint>* vertex_map_boundary = ib.data().meshFunction("vertex map");

      for (int j = 0; j < DIM; ++j) {
        std::stringstream buf_osstr;
        std::stringstream surf_file_name;
        int k =(i)*DIM+j;
        buf_osstr <<std::setfill('0') << std::setw(6)<<k;
        surf_file_name<< "surf_nodes_mesh_func" <<buf_osstr.str() << ".bin";

        File surfbin(surf_file_name.str());
        *surf_mesh_funcs_dist[DIM*((m )%NO_SAMPLES)+j] = 0.0;
        surfbin >> (*surf_mesh_funcs_dist[k]);//movevertes;//
        std::stringstream velo_file_name;
        velo_file_name<< "velo_nodes_mesh_func" <<buf_osstr.str() <<".bin";
        File velobin(velo_file_name.str());
        *velo_mesh_funcs_dist[DIM*((m )%NO_SAMPLES)+j] = 0.0;
        velobin >> (*velo_mesh_funcs_dist[DIM*((m )%NO_SAMPLES)+j]);
      }
    }
    File surface_file("surface000000.bin");
    surface_file>>testsurface;
    testsurface.sync_ghosts();
    File boolbc_file("boundary000000.bin");
    boolbc_file>>boolbc;
    boolbc.sync_ghosts();

    // Prepare mesh
    MeshFunction<dolfin::uint> cell_subdomains_marker(mesh);
    cell_subdomains_marker.init(mesh.topology().dim());
    cell_subdomains_marker = 0;
    BoundaryMesh bmesh(mesh);
    
    // Convert from 0-dim mesh function (nodes) to 2-dim mesh function (faces)
    if(bmesh.numCells())
    {
      MeshFunction<dolfin::uint>* vertex_map = bmesh.data().meshFunction("vertex map");
      MeshFunction<dolfin::uint>* cell_map = bmesh.data().meshFunction("cell map");
      real value = 0.0;
      dolfin::uint number = 1;
      dolfin::uint gi=0;
    
    for (CellIterator facet(bmesh); !facet.end(); ++facet) 
    {
        int markers[NO_SUBDOMAINS+1] = {0, 0, 0, 0, 0};
        for (VertexIterator vertex(*facet); !vertex.end(); ++vertex) 
        {
          gi=(mesh.distdata().get_global(vertex_map->get(vertex->index()),0));
          testsurface.vector().get(&value, number,&gi);
          markers[int(value)] += 1;
        }

        for (int i = 0; i < NO_SUBDOMAINS+1; ++i) 
          if (markers[SUB_DOMAIN_PRIORITIES[i]]) 
          {
            sub_domains_facets.set(cell_map->get(facet->index()),SUB_DOMAIN_PRIORITIES[i]);
            Facet fc(mesh, cell_map->get(facet->index()));
            Cell cc(mesh, fc.entities(mesh.topology().dim())[0]);
            cell_subdomains_marker.set(cc.index(),SUB_DOMAIN_PRIORITIES[i]);
            if(i == 0)
            {
              if(markers[SUB_DOMAIN_PRIORITIES[i]]<3)
              {
                sub_domains_facets.set(cell_map->get(facet->index()),SUB_DOMAIN_PRIORITIES[1]);
                cell_subdomains_marker.set(cc.index(),SUB_DOMAIN_PRIORITIES[1]);
              }
            }
            break;
          }
      }
    }
  }
  //-----------------------------------------------------------------------------------------------------------------------
  //Define the surface domains and movement for the refined mesh
  // TODO: change order on if and else
  else
  {
    // Solid regions, copied from heart-valves
    if(exist_solid_file)
    {
      for (CellIterator c(mesh); !c.end(); ++c)
      {
        Cell& cell = *c;
        Point mp = cell.midpoint();

        bool bfnd = false;
        dolfin::uint bfnd_s=0;

        Array<unsigned int> overlap_cells;
        overlap_cells.clear();
        idetector->overlap(mp, overlap_cells);

        for(int i=0; i < overlap_cells.size(); i++)
        {
          Cell testcell(*solid_mesh, overlap_cells[i]);
          if (solid_mesh->type().intersects(testcell,mp))
          {
            bfnd = true;
            bfnd_s=1;
            dolfin::uint bfnd_s=1;

            break;
          }
        }
        solid_cells.set(cell, bfnd);
      }
    }

    for (CellIterator c(mesh); !c.end(); ++c)
    {
      Cell& cell = *c;
      if(solid_cells.get(c->index()))
      {
        for (VertexIterator v(cell); !v.end(); ++v)
        {
          gi=(mesh.distdata().get_global(v->index(),0));
          value = 1.0;
          solidvertices.vector().add(&value, number, &gi);
          // solid_vertices.set(v->index(), true); 
        }
      }
    }
    solidvertices.vector().apply();
    solidvertices.sync_ghosts();

    for (VertexIterator v(mesh); !v.end(); ++v)
    {
      gi=(mesh.distdata().get_global(v->index(),0));
      solidvertices.vector().get(&value, number, &gi);
      if(value>0.0)
      {
        solid_vertices.set(v->index(), true);
        value = 1.0;
        solidvertices.vector().set(&value, number, &gi);
      }
    }
    solidvertices.vector().apply();
    solidvertices.sync_ghosts();
    // Solid regions finished. Now doing the same for porous regions. Should really make functions for this instead of copying code...
    if(exist_porous_file)
    {
      for (CellIterator c(mesh); !c.end(); ++c)
      {
        Cell& cell = *c;
        Point mp = cell.midpoint();

        bool bfnd = false;
        dolfin::uint bfnd_s=0;

        Array<unsigned int> overlap_cells;
        overlap_cells.clear();
        idetector_porous->overlap(mp, overlap_cells);

        for(int i=0; i < overlap_cells.size(); i++)
        {
          Cell testcell(*porous_mesh, overlap_cells[i]);
          if (porous_mesh->type().intersects(testcell,mp))
          {
            bfnd = true;
            bfnd_s=1;
            dolfin::uint bfnd_s=1;

            break;
          }
        }
        porous_cells.set(cell, bfnd);
      }
    }

    for (CellIterator c(mesh); !c.end(); ++c)
    {
      Cell& cell = *c;
      if(porous_cells.get(c->index()))
      {
        for (VertexIterator v(cell); !v.end(); ++v)
        {
          gi=(mesh.distdata().get_global(v->index(),0));
          value = 1.0;
          porousvertices.vector().add(&value, number, &gi);
        }
      }
    }
    porousvertices.vector().apply();
    porousvertices.sync_ghosts();

    for (VertexIterator v(mesh); !v.end(); ++v)
    {
      gi=(mesh.distdata().get_global(v->index(),0));
      porousvertices.vector().get(&value, number, &gi);
      if(value>0.0)
      {
        value = 1.0;
        porousvertices.vector().set(&value, number, &gi);
      }
    }
    // Porous regions finished. And now the same for papillary muscle regions. Stop being lazy and write a function instead of copying code!
    if(exist_papillary_file)
    {
      for (CellIterator c(mesh); !c.end(); ++c)
      {
        Cell& cell = *c;
        Point mp = cell.midpoint();

        bool bfnd = false;
        dolfin::uint bfnd_s=0;

        Array<unsigned int> overlap_cells;
        overlap_cells.clear();
        idetector_papillary->overlap(mp, overlap_cells);

        for(int i=0; i < overlap_cells.size(); i++)
        {
          Cell testcell(*papillary_mesh, overlap_cells[i]);
          if (papillary_mesh->type().intersects(testcell,mp))
          {
            bfnd = true;
            bfnd_s=1;
            dolfin::uint bfnd_s=1;

            break;
          }
        }
        papillary_cells.set(cell, bfnd);
      }
    }

    for (CellIterator c(mesh); !c.end(); ++c)
    {
      Cell& cell = *c;
      if(papillary_cells.get(c->index()))
      {
        for (VertexIterator v(cell); !v.end(); ++v)
        {
          gi=(mesh.distdata().get_global(v->index(),0));
          value = 1.0;
          papillaryvertices.vector().add(&value, number, &gi);
        }
      }
    }
    papillaryvertices.vector().apply();
    papillaryvertices.sync_ghosts();

    for (VertexIterator v(mesh); !v.end(); ++v)
    {
      gi=(mesh.distdata().get_global(v->index(),0));
      papillaryvertices.vector().get(&value, number, &gi);
      if(value>0.0)
      {
        papillary_vertices.set(v->index(), true);
        value = 1.0;
        papillaryvertices.vector().set(&value, number, &gi);
      }
    }
    // Papillary muscle region finished. Next time, don't copy code!

    MeshFunction<dolfin::uint> cellfunction(mesh, 2);

    SurfaceDistribution surfdis(mesh, surf_mesh_funcs_dist, velo_mesh_funcs_dist, sub_domains_facets, sub_domains_nodes, fix_point, fix_point_core, boolbc, *fform, testsurface, centrum, mitral_point, mitral_point_core, backup, hmin);

    if (dolfin::MPI::processNumber() == 0)
    {
      message("fix_point %d", fix_point);
      message("fix_point_core %d", fix_point_core);
      message("mitral_point %d", mitral_point);
      message("mitral_point_core %d", mitral_point_core);
      message("centrum %g", centrum[0]);
      message("centrum %g", centrum[1]);
      message("centrum %g", centrum[2]);
    }
    File solid_file("solid.bin");
    solid_file<<solidvertices;
    File porous_file("porous.bin");
    porous_file<<porousvertices;
    File surface_file("surface.bin");
    surface_file<<testsurface;
    File boolbc_file("boundary.bin");
    boolbc_file<<boolbc;

    File Test("solid.pvd");
    Test<<solid_cells;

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

        surfbin << (*surf_mesh_funcs_dist[k]);

        velobin << (*velo_mesh_funcs_dist[k]);

      }

    }

  }

  //-----------------------------------------------------------------------------------------------------------------------
  //scale the model such that the volume mesh is in dm
  if(!chkp.restart()){
    for (VertexIterator vertex(mesh); !vertex.end(); ++vertex) {
      Vertex v(mesh, vertex->index());
      for (int j = 0; j < DIM; ++j){ 
        v.x()[j] = scale*v.x()[j];
      }
    }
  }

  getMinimumCellSize(mesh,hminlocal);
  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);  

  MPI_Allreduce(&hminlocal, &hmin, 1, MPI_DOUBLE,MPI_MIN, dolfin::MPI::DOLFIN_COMM);


  if (dolfin::MPI::processNumber() == 0)
    message("fix point set in main %d", fix_point);

  /////////////////////////////////////////////////////////////////////////////
  // Set initial and boundary conditions 
  ///////////////////////////////////////////////////////////////////////////// 

  Function f(mesh, 0.0); // Source function

  // Boundary conditions for momentum equation 
  MBC_Function bcf_mom_wall(mesh);
  MBC_Function bcf_mom_in(mesh);

  // Boundary condition for continuity equation 
  Function bcf_con(mesh, 0.0);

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
      mass_flow_rate_inflow);
//      &mitral_valve);


  

  // Load the boundary marker for the sub domains: inflow, outflow, wall
  dolfin_debug("sub domains assigned");

  // Momentum equation (systole)
  DirichletBC bc_mom_sys_wall(bcf_mom_wall, sub_domains_facets, WALL_BOUNDARY);
  DirichletBC bc_mom_sys_inflow(bcf_mom_in, sub_domains_facets, INFLOW_BOUNDARY);

  // Continuity equation (systole)
  DirichletBC bc_con_sys_outflow(bcf_con, sub_domains_facets, OUTFLOW_BOUNDARY);
  // MV open in systole
//  DirichletBC bc_con_sys_inflow(bcf_con, sub_domains_facets, INFLOW_BOUNDARY);

  // Momentum equation (diastole)
  DirichletBC bc_mom_dia_wall(bcf_mom_wall, sub_domains_facets, WALL_BOUNDARY);
  // DirichletBC bc_mom_dia_wall(bcf_mom_inflow, sub_domains_facets, WALL_BOUNDARY); //TODO: use this one to check all boundary facets for inflow
  // and not only bc_mom_dia_inflow. Currently not pushed to array of BC
  DirichletBC bc_mom_dia_outflow(bcf_mom_in, sub_domains_facets, OUTFLOW_BOUNDARY); 
  DirichletBC bc_mom_dia_inflow(bcf_mom_inflow, sub_domains_facets, INFLOW_BOUNDARY);
  // DirichletBC bc_mom_dia_no_inflow(bcf_mom_no_inflow, sub_domains_facets, INFLOW_BOUNDARY);


  // Continuity equation (diastole)
//  DirichletBC bc_con_dia_inflow(bcf_con, mesh, mitral_valve); // Pressure = 0 only new mitral valve area
  DirichletBC bc_con_dia_inflow(bcf_con, sub_domains_facets, INFLOW_BOUNDARY); // Pressure = 0 on the whole MV subdomain

  // BC for isovolumetric phase not created in this version. 
  // Thus 2 could be enough instead of 3
  Array<BoundaryCondition*> bc_mom[3]; 
  Array<BoundaryCondition*> bc_con[3];

  // BC for Systole
  bc_mom[CONTRACTION_PHASE].push_back(&bc_mom_sys_wall);
  bc_mom[CONTRACTION_PHASE].push_back(&bc_mom_sys_inflow);
//  bc_con[CONTRACTION_PHASE].push_back(&bc_con_sys_inflow);
  bc_con[CONTRACTION_PHASE].push_back(&bc_con_sys_outflow);

  // BC for Diastole
  bc_mom[EXPANSION_PHASE].push_back(&bc_mom_dia_wall);
  bc_mom[EXPANSION_PHASE].push_back(&bc_mom_dia_outflow);
  bc_mom[EXPANSION_PHASE].push_back(&bc_mom_dia_inflow);
  // bc_mom[EXPANSION_PHASE].push_back(&bc_mom_dia_no_inflow);
  bc_con[EXPANSION_PHASE].push_back(&bc_con_dia_inflow);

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
    testmesh.push_back(new Function); 
    testvec.push_back(new Vector);
    testmesh[l]->init(fake, *testvec[l], *fform, 0);
    testmesh[l]->vector().zero();
    testmesh[l]->sync_ghosts();
  }

  for (int l = 0; l<DIM+1; l++){
    testmeshNEW.push_back(new Function); 
    testvecNEW.push_back(new Vector);
    testmeshNEW[l]->init(fake, *testvecNEW[l], *fform, 0);
    testmeshNEW[l]->vector().zero();
    testmeshNEW[l]->sync_ghosts();
  }

  uint gi_neighbor; 
  real vertexvalue = 0.0;
  real vertexnumber = 0.0;
  for (int i = 0; i < NO_SAMPLES; ++i) {
    for (int j = 0; j < DIM; ++j) {
      surf_mesh_funcs_dist_new.push_back(new MeshFunction<double>(fake, 0));
      velo_mesh_funcs_dist_new.push_back(new MeshFunction<double>(fake, 0));
    }
  }

  MeshFunction<dolfin::uint> colors;
  colors.init(fake,fake.topology().dim());
  colors=dolfin::MPI::processNumber();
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
        gi=(fake.distdata().get_global(vertex->index(),0));
        testsurface.vector().get(&value, number,&gi);
        if(value>0.0)
        {
          for (VertexIterator v(*vertex); !v.end(); ++v){
            gi_neighbor=(fake.distdata().get_global(v->index(),0));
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
      testmeshNEW[l]->sync_ghosts();
    }

    for (VertexIterator v(fake); !v.end(); ++v){
      Vertex vertex(fake,  v->index());
      gi=(fake.distdata().get_global(vertex.index(),0));
      testsurface.vector().get(&value, number,&gi);
      if (!fake.distdata().is_ghost(vertex.index(), 0)) 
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
      testmeshNEW[l]->sync_ghosts();
    }  

    for (VertexIterator v(fake); !v.end(); ++v){
      Vertex vertex(fake,  v->index());
      gi=(fake.distdata().get_global(vertex.index(),0));
      boolbc.vector().get(&value, number,&gi);
      if(value){
        if((fake.distdata().is_ghost(vertex.index(), 0))){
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
          gi=(fake.distdata().get_global(vertex->index(),0));
          boolbc.vector().get(&value, number,&gi);
          if(value){
            (*surf_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j])(*vertex) = scale*surf_mesh_funcs_dist[DIM*((m)%NO_SAMPLES)+j]->get(vertex->index());
          }
          else
            (*surf_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j])(*vertex) = 0.0;
        }
      }
    }

    for (int j = 0; j < DIM; ++j){
      for (VertexIterator vertex(fake); !vertex.end(); ++vertex) {
        gi=(fake.distdata().get_global(vertex->index(),0));
        boolbc.vector().get(&value, number,&gi);
        if(value){
          testmeshNEW[j]->vector().get(&vertexvalue, number,&gi);
          (*surf_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j])(*vertex) = scale*vertexvalue;
        }
        else
          (*surf_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j])(*vertex) = 0.0;
      }
    }
  }
  for(int k = 0; k<NO_SAMPLES; k++){
    int m = k+NO_SAMPLES;
    double mmm1 = 1/intervals[(m-1)%NO_SAMPLES];
    double mp1m = 1/intervals[m%NO_SAMPLES];

    for (int j = 0; j < DIM; ++j) {
      velo_mesh_funcs_dist_new.push_back(new MeshFunction<double>(fake, 0));
      for (VertexIterator vertex(fake); !vertex.end(); ++vertex) {
        (*(velo_mesh_funcs_dist_new[DIM*(m%NO_SAMPLES)+j]))(*vertex) = 0.5
          * (  (mmm1 - mp1m) * (*(surf_mesh_funcs_dist_new[DIM*((m  )%NO_SAMPLES)+j]))(*vertex)
              + (-mmm1)       * (*(surf_mesh_funcs_dist_new[DIM*((m-1)%NO_SAMPLES)+j]))(*vertex)
              + (mp1m)        * (*(surf_mesh_funcs_dist_new[DIM*((m+1)%NO_SAMPLES)+j]))(*vertex));
      }
    }


  }
  Heart_Deformer heart_def_new(mesh, surf_mesh_funcs_dist_new, velo_mesh_funcs_dist_new);
  //-----------------------------------------------------------------------------------------------------------------------
  Function U;
  Function U0(mesh, 0.0);

  // Set step size to the largest power of 10 ≤ hmin, e.g. 0.01 for hmin=0.074
  real time_step_size = pow(10, floor(log10(hmin))) * 10; // TODO: Remove *10. The MV mesh has a few small cells that cause the time step to become super small, so the *10 makes it more reasonable with the current mesh.
  const real T = sample_times[NO_SAMPLES]*0.001;  // time for one cycle in seconds

  // Fixed time step
  // Write initial time step to file to be able to read it at restart from chkp (Frida) 
  if(!chkp.restart())
  {
     if(dolfin::MPI::processNumber() == 0)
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
      &bc_mom[0],
      &bc_con[0],
      f,
      viscosity,
      shear_modulus,
      density_f,
      density_s,
      K_inv,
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
      solid_cells,    // MeshFunction, for filling out phi_solid for form file
      solid_vertices, // MeshFunction, for deformation
      solidvertices,  // Function. Why both?
      porous_cells,
      porousvertices,
      papillary_cells,
      papillary_vertices,
      papillaryvertices,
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

  for (int i = 0; i < DIM*NO_SAMPLES; ++i)
  {
    delete surf_mesh_funcs_dist[i];
    delete velo_mesh_funcs_dist[i];
    delete surf_mesh_funcs_dist_new[i];
    delete velo_mesh_funcs_dist_new[i];
  }
  if(exist_solid_file)
  {
    delete solid_mesh;
    delete idetector;
  }
  if(exist_porous_file)
  {
    delete porous_mesh;
    delete idetector_porous;
  }
  if(exist_papillary_file)
  {
    delete papillary_mesh;
    delete idetector_papillary;
  }
}

// TODO cleanup: moved here from WriteFile.cpp
int prepare_data() 
{
    // Mark surface mesh elements (inflow, outflow, etc)
    // Write result to the file label.xml
    std::string surface_mesh_name = UMU_DATA_DIR + "LV_RSurf_manual_annulus.xml"; 
 
    dolfin_set("Mesh read in serial", true);

    Mesh surface_mesh(surface_mesh_name); 
  
    MeshFunction<int> cellfunction(surface_mesh, 2);
    cellfunction = 100;

    std::string file_lbl = UMU_DATA_DIR + "MV_label-ellipse.lbl"; 

    const char *cstr = file_lbl.c_str();
    std::ifstream off(cstr);
    if (!off.is_open())
    {
      dolfin::error("Unable to open file.");
    }
    std::string line_lbl;

    bool comment = true;
    uint counter = 0; 
    std::getline(off, line_lbl);

    while (!off.eof())
    {
      std::getline(off, line_lbl);
      
      if(counter < surface_mesh.numCells()) // FIXME: improve (frida)
        cellfunction.set(counter, atoi(line_lbl.c_str())); 
      
      counter ++;
    }

    File test(UMU_DATA_DIR + "label.xml"); 
    test << cellfunction;
  
  return 0;
}

int main(int argc, char* argv[])
{
  
  // Setup DOLFIN
  dolfin_init(argc, argv); 

  // TODO : temporary solution to remove dependency on WriteFile.cpp
  //getcwd(UMU_DATA_DIR, sizeof(UMU_DATA_DIR));
  //strcat(UMU_DATA_DIR, "/data");

  // Mark mesh surface elements (wall = 1, outflow = 2, inflow = 3)
  if(dolfin::MPI::processNumber() == 0)
  {
    prepare_data();
  }

  // Wait for surface data file to be written by master process
  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);
  
  timeval s_time;
  gettimeofday(&s_time, NULL);
  Checkpoint chkp;
  int iter = 0;
  long w_limit = 0;
  dolfin_set("Mesh read in serial", false);

  Mesh mesh;
  Mesh* solid_mesh = 0;
  Mesh* porous_mesh = 0;
  Mesh* papillary_mesh = 0;
  unicorn_init(argc, argv, mesh, chkp, w_limit, iter, solid_mesh, porous_mesh, papillary_mesh);

  const std::string output_format = dolfin_get("output_format");  
  
  if(output_format == "vtk")
    dolfin_set("solution file name","solution.pvd");
  else if(output_format == "binary")
    dolfin_set("solution file name","solution.bin"); 

  unicorn_solve(mesh, chkp, w_limit, s_time, iter, 0, 0, &alesolve, solid_mesh, porous_mesh, papillary_mesh);

  dolfin_finalize();
  return 0;
}
