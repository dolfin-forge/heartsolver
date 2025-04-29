// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.

// Modified by 
//   Matthias Aechtner 2008
//   Jeannette Spuhler, 2009

// First added:  2002-11-29
// Last changed: 2017-06-25
//ALESolver.cpp is parent to HeartSolver.cpp and is child to TimeDependentSolver.cpp

#include <iostream>
#include <sstream>
#include <vector>
#include <algorithm>
#include <stdlib.h>
#include <iomanip>
#include <dolfin.h>
#include <ufc.h>
#include <dolfin/fem/UFC.h>
#include <dolfin/fem/Form.h>
#include "heart.h"
#include "ALESolver.h"
#include "FormFactory.h"

using namespace dolfin;
using namespace dolfin::unicorn;
using namespace std;
ALESolver::ALESolver(Mesh& mesh, Function& velocity,Function& initial_velocity,
    Array <BoundaryCondition*>& bc_mom,
    Array <BoundaryCondition*>& bc_con,
    Function& f,
    real viscosity,
    real shear_modulus,
    real density_f,
    real density_s,
    real K_inv,
    real T,
    real time_step_size,
    Mesh_Deformer&  mesh_deformer,
    MBC_Function& bcf_mom_wall,
    MBC_Function& bcf_mom_in,
    BoundaryMesh& boundary_mesh,
    dolfin::uint& fix_point,
    dolfin::uint& fix_point_core,
    Function& boolbc,
    MeshFunction<bool>& solid_cells,
    MeshFunction<bool>& solid_vertices,
    Function& solidvertices,
    MeshFunction<bool>& porous_cells,
    Function& porousvertices,
    MeshFunction<bool>& papillary_cells,
    MeshFunction<bool>& papillary_vertices,
    Function& papillaryvertices,
    Function& testsurface,
    real centrum[],
    Checkpoint& chkp,
    real& mass_flow_rate,
    MeshFunction<dolfin::uint>& sub_domains_facets,
    dolfin::uint& mitral_point,
    dolfin::uint& mitral_point_core,
    real& phi,
    real& theta,
    InflowProfile &inflow_profile) :
      TimeDependentPDE(mesh, bc_mom, T, "real"),
      U(velocity),
      U0(initial_velocity),
      mu_f(viscosity),
      mu_s(shear_modulus),
      rho_f(density_f),
      rho_s(density_s),
      bc_mom(bc_mom),
      bc_con(bc_con),
      phase(CONTRACTION_PHASE),
      mesh_deformer(mesh_deformer),sample(0),cell_marker(mesh), indices(0),
      c_indices(0), node_normal(mesh), cell_b_marker(mesh),
      fix_point(fix_point),  h0(mesh), qual(mesh), smoothed_cells(mesh),
      solid_cells(solid_cells), original_solid_cells(solid_cells), solid_vertices(solid_vertices), solidvertices(solidvertices),
      porous_cells(porous_cells),
      papillary_vertices(papillary_vertices),
      smoother(0), lsmoother(0), masked_vertices(mesh), pfile("velo.bin"),
      afile("stabi.bin"), chkp(chkp), vec(0), alpha_marker(mesh), enblad_marker(mesh),
      fix_point_core(fix_point_core), mass_flow_rate(&mass_flow_rate), sub_domains_facets_ale(sub_domains_facets), old_volume(0), mitral_point(mitral_point), mitral_point_core(mitral_point_core), check_restart(false), cfl(0.1), tolerance(1.0e-02), total_Entry(0.0), phi(&phi), theta(&theta)
{
  real beta = dolfin_get("beta");
  //which phase
  if(beta>0.0)
    phase = CONTRACTION_PHASE; 
  else
    phase = EXPANSION_PHASE;

  if(dolfin::MPI::processNumber() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");
  cfl=dolfin_get("adapt_tol");
  k = cfl*time_step_size;

  message("k %f, timestep: %f, final T %f, cfl %f", k, time_step_size, T, cfl);  
  no_samples = NO_CYCLES*sample_times[NO_SAMPLES];
  message("sample %f, %d, %d, %f, %d", T, no_samples, NO_CYCLES,
      sample_times[NO_SAMPLES],NO_SAMPLES); // frida - %d - no_samples 

  if(chkp.restart()){
    this->t = chkp.restart_time()+k;
    message("set time %f", this->t);
    check_restart = true;
  }


  numberofcores = dolfin::MPI::numProcesses();
  area = 0;

  savecounter = 1;
  while((time_step_size*savecounter)<1e-3)
    savecounter=10.0*savecounter;

  message("savecounter: %d", savecounter);
  setParameters();

  kf = new Function(mesh, k);
  Function* lmbdaf = new Function(mesh, 0.0 * 2.0 / 3.0 );

  FormFactory(mesh,
      a, L, aC, LC, aS, LS, aGrad, LGrad,
      U, U0, Um, W, Wm, P, mu, d1, d2, d3, rho, K_invf, phi_solid, phi_porous, *kf, f, MeanP, normal_ale, alpha, enblad, S, vol_inv);

  init(*a, *L, 0,0,0);
  init(U, U0);

  // The index (4th arg) is for the dofmap. Has to match when setting values in
  // the Function's vector later. It sets the size of the vector (2nd arg) by
  // matching it to arguments to the form, and thereby to the correct finite
  // element space. E.g. gradUx is linked to the 0th argument of LGrad, which is
  // (implicitly) the trial function, which is on a d*d vector element on cell
  // level (Discontinuous Lagrange, 0 degree => piecewise constant on cell
  // level). Index 1 would have corresponded to the second argument, which is u,
  // i.e. vector of length d on vertex level. Index 2 would have corresponded to
  // vol_inv, i.e. a constant on cell level.
  Um.init(mesh, Umx, *L, 3);
  W.init(mesh, Wx, *L, 0);
  W0.init(mesh, W0x, *L, 0);
  X0.init(mesh, X0x, *L, 0);
  Xtmp.init(mesh, Xtmpx, *L, 0);
  Xtmp2.init(mesh, Xtmp2x, *L, 0);
  X.init(mesh, Xx, *L, 0);
  Xinc.init(mesh, Xincx, *L, 0);
  Wm.init(mesh, Wmx, *L, 3);
  P.init(mesh, Px, *aC, 0);
  d1.init(mesh, d1x, *L, 8);
  d2.init(mesh, d2x, *L, 9);
  d3.init(mesh, d3x, *L, 9);
  U_eval.init(mesh,Uevalx,*L,0);
  U_eval_mean.init(mesh,Uevalmeanx,*L,3);
  alpha.init(mesh, Alphax,*L,9);
  enblad.init(mesh, Enbladx,*L,9);
  Fake.init(mesh, ALEx,*L,0);
  dtu.init(mesh, dtux, *L, 0);
  Ela.init(mesh, Elax, *L, 0);
  phi_solid.init(mesh, phi_solidx, *L, 9);
  phi_porous.init(mesh, phi_porousx, *L, 9);
  mu.init(mesh, mux, *L, 9);
  rho.init(mesh, rhox, *L, 9);
  K_invf.init(mesh, K_inv);
  S.init(mesh, Sx, *aS, 0);
  S0.init(mesh, S0x, *aS, 0);
  Sdot.init(mesh, Sdotx, *aS, 0);
  Sdot0.init(mesh, Sdot0x, *aS, 0);
  gradU.init(mesh, gradUx, *aGrad, 0);
  triple_shear.init(mesh, triple_shearx, *LGrad, 2);
  triple_strain.init(mesh, triple_strainx, *LGrad, 2);
  triple_rotation.init(mesh, triple_rotationx, *LGrad, 2);
  Stmp.init(S.vector().size());
  Sresidual.init(S.vector().size());
  vol_inv.init(mesh, vol_invx, *LS, 4); // Index? 4 should correspond to mu, i.e. piecewise constant on cell level, which is ok
  cell_qual_global.init(mesh, cell_qual_globalx, *LS, 4); 

  for (int l = 0; l<DIM; l++){
    testmesh.push_back(new Function); 
    testvec.push_back(new Vector);
    testmesh[l]->init(mesh, *testvec[l], *aC, 0);
    testmesh[l]->vector().zero();
    testmesh[l]->sync_ghosts();
  }

  alesurface.init(mesh, surfacevec, *aC, 0);
  alebool.init(mesh, boolvec, *aC, 0);


  // initialize special BC for moving boundaries
  bcf_mom_in.init(W, *L);
  bcf_mom_wall.init(W, *L);
  inflow_profile.init(W, *L);
  normal_ale.init(mesh, normalx, *L, 15);
  normal_ale.sync_ghosts();

  func.push_back(&U);
  func.push_back(&U0);
  func.push_back(&Um);
  func.push_back(&W);
  func.push_back(&W0);
  func.push_back(&Xtmp);
  func.push_back(&X0);
  func.push_back(&Wm);
  func.push_back(&P);
  func.push_back(&d1);
  func.push_back(&d2);
  func.push_back(&U_eval);
  func.push_back(&U_eval_mean);
  func.push_back(&alpha);
  func.push_back(&enblad);
  func.push_back(&Fake);
  func.push_back(&dtu);
  func.push_back(&d3);
  func.push_back(&normal_ale);
  func.push_back(&alesurface);
  func.push_back(&alebool);
  func.push_back(&phi_solid); // Order probably matters here, but I don't know where to put this. Is func purely for checkpoint?
  func.push_back(&phi_porous);
  func.push_back(&mu);
  func.push_back(&rho);
  func.push_back(&S);
  func.push_back(&Sdot);
  func.push_back(&vol_inv);

  if(!chkp.restart()){
    alesurface.vector() = testsurface.vector();
    alesurface.sync_ghosts();

    alebool.vector() = boolbc.vector();
    alebool.sync_ghosts();
  }

  //init(*a, *L, 0,0,0);
  definedofs(*L);
  if(!indices) {
    error("indices not initialized for constructor");
  }

  if(chkp.restart()){
    message("before adding %.50f", (chkp.restart_time()+k)*1000.0*((real)savecounter));
    real step = (chkp.restart_time()+k)*1000.0+1e-5;
    message("before ceil %.50f", step);
    real step_2 = (chkp.restart_time()+k)*1000.0+1e-5;
    message("before ceil %.50f", step_2);
    sample = floor(step);
    sample = sample+1;
    int solution_sample = floor(step); //floor(step_2)+1;
    chkp.load(func);
    solutionfile.set_counter(solution_sample+1);
    message("before ceil %.50f", step_2);

    if(beta){
      if (step<iso_sys_dia[1])
        phase= CONTRACTION_PHASE;
      if (step>=iso_sys_dia[1])
        phase = EXPANSION_PHASE;
    }

    else{
      real time_phase =(t*1000)/sample_times[NO_SAMPLES];
      time_phase = time_phase + 1e-7;
      int l=floor(time_phase);
      double L =floor(time_phase);  //(double) l; 
      real ms_since_cycle_start = t*1000.0-L*sample_times[NO_SAMPLES]+1e-7;

      if (iso_sys_dia[0]<=ms_since_cycle_start && ms_since_cycle_start<iso_sys_dia[1])
        phase= CONTRACTION_PHASE;
      else
        phase = EXPANSION_PHASE;
    }

    message("before ceil %.50f", step_2);
    message("solution %d, sample %d, phase %d",solution_sample, sample, phase);
  }

  u0();

  //write files
  std::pair<Function*, std::string> u_output(&Fake, "Velocity");//velocity relative to apex is saved
  std::pair<Function*, std::string> p_output(&P, "Pressure");
  std::pair<Function*, std::string> s_output(&solidvertices, "Solid");
  std::pair<Function*, std::string> b_output(&porousvertices, "Porous");
  std::pair<Function*, std::string> a_output(&papillaryvertices, "Papillary Muscles");
  std::pair<Function*, std::string> q_output(&cell_qual_global, "Cell Quality");
  std::pair<Function*, std::string> sh_output(&triple_shear, "Shear");
  std::pair<Function*, std::string> el_output(&triple_strain, "Strain");
  std::pair<Function*, std::string> rr_output(&triple_rotation, "Rotation");
  output.push_back(u_output);
  output.push_back(p_output);
  output.push_back(s_output);
  output.push_back(b_output);
  output.push_back(a_output);
  output.push_back(q_output);
  output.push_back(sh_output);
  output.push_back(el_output);
  output.push_back(rr_output);

  real *ale_block = new real[nsd * local_dim * mesh.numCells()];
  uint *ale_indices = new uint[nsd * local_dim * mesh.numCells()];
  MeshFunction<bool> ale_vertex;
  ale_vertex.init(mesh,0);
  ale_vertex = false;
  uint ri = 0;
  uint w_i = 0;
  uint gi_ale = 0;
  real value_ale =0.0;
  uint number_ale = 0;
  outflowindex = 0;
  bool outbool = true;

  for (CellIterator cell(mesh); !cell.end(); ++cell)
  {
    for (uint i = 0; i < nsd; i++) {
      for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
        if (!ale_vertex.get(*vertex) && !mesh.distdata().is_ghost(vertex->index(), 0)) {
          ale_block[w_i]=(node_normal.normal[i]).get(vertex->index());
          ale_indices[w_i++] = indices[ri];
          gi_ale=(mesh.distdata().get_global(vertex->index(),0));
          alesurface.vector().get(&value_ale, number_ale,&gi_ale);
          if ( i == 2)
            ale_vertex.set(*vertex, true);	    
        }
        ri++;
      }	  
    }
  }

  normal_ale.vector().set(ale_block,w_i, ale_indices);
  normal_ale.vector().apply();
  normal_ale.sync_ghosts();
  Presidual.init(P.vector().local_size());
  cell_marker.init(mesh.topology().dim());

  // Set function values for different subdomains
  init_subdomain_function(porous_cells, phi_porous, 0.0, 1.0);
//  init_subdomain_function(solid_cells, phi_solid, 0.0, 1.0);
//  init_subdomain_function(solid_cells, mu, mu_s, mu_f);
//  init_subdomain_function(solid_cells, rho, rho_s, rho_f);
//  init_subdomain_function(papillary_cells, phi_solid, 0.0, 1.0); // Setting only papillary muscles solid in systole, later everything
//  init_subdomain_function(papillary_cells, mu, mu_s, mu_f); // Temporary only papillary muscles solid in systole
//  init_subdomain_function(papillary_cells, rho, rho_s, rho_f); // Temporary only papillary muscles solid in systole
  // Temporary test with nothing solid in systole
  init_subdomain_function(solid_cells, phi_solid, 1.0, 1.0);
  init_subdomain_function(solid_cells, mu, mu_f, mu_f);
  init_subdomain_function(solid_cells, rho, rho_f, rho_f);

  has_outflow = false;
  normal_index = 0;
  total_outflow = 0.0;
  total_outflow_parallel = 0.0;
  Mean_parallel = 0;

  //needed to calculate number of points which are included in outflow area
  ALESolver::containsoutflow(mesh, has_outflow, centrum, normal_index, total_outflow);

  if(!chkp.restart())
    MPI_Allreduce(&total_outflow,&total_outflow_parallel, 1, MPI_DOUBLE,MPI_SUM, dolfin::MPI::DOLFIN_COMM); 


  for (int i=0;i<DIM;i++){
    obs_velo.push_back(0.0);
    obs_pos.push_back(0.0);
    space_shift.push_back(0.0);
    new_obs_pos.push_back(0.0);
    n_core_inflow.push_back(0.0);
  }

  MPI_Status root_status;
  if(dolfin::MPI::processNumber() == fix_point_core){
    Vertex apex_point(mesh,mesh.distdata().get_local(fix_point, 0));

    root = dolfin::MPI::processNumber();
    new_obs_pos[0] = apex_point.x()[0];
    new_obs_pos[1] = apex_point.x()[1];
    new_obs_pos[2] = apex_point.x()[2];
    if(!chkp.restart()){
      obs_pos[0] = apex_point.x()[0];
      obs_pos[1] = apex_point.x()[1];
      obs_pos[2] = apex_point.x()[2];
    }
    else
    {
      std::ifstream myfile("variables.txt");
      std::string line;
      int i = 0;
      std::vector<real> savevalue;
      std::vector<real>::iterator it;
      if (myfile.is_open())
      {
        while(std::getline(myfile, line)) {
          i++;
          std::stringstream linestream(line);
          getline(linestream, line);
          savevalue.push_back(atof(line.c_str()));
        }
      }
      it=savevalue.begin();
      for(int k =0; k<5; k++)
        it++;
      for(int k =0; k<DIM; k++){
        obs_pos[k] = *it;
        it++;
      }
      for(int k =0; k<2; k++)
        it++;
      total_outflow_parallel =*it;
    }

    for (int i = 0; i < dolfin::MPI::numProcesses(); i++)
      if (i != root)
        MPI_Send(&root, 1, MPI_UNSIGNED, i, 0, dolfin::MPI::DOLFIN_COMM);
  }
  else
    MPI_Recv(&root, 1, MPI_UNSIGNED, MPI_ANY_SOURCE, 0, dolfin::MPI::DOLFIN_COMM, &root_status);

  MPI_Bcast(&obs_pos[0], obs_pos.size(),MPI_DOUBLE, root , dolfin::MPI::DOLFIN_COMM);
  MPI_Bcast(&total_outflow_parallel, obs_pos.size(),MPI_DOUBLE, root , dolfin::MPI::DOLFIN_COMM);


  delete[] ale_indices;
  delete[] ale_block;
  //elastic smoother

  mqual = new MeshQuality(mesh);
  mqual->meshQuality();

  h0.init(mesh.topology().dim());
  alpha_marker.init(mesh.topology().dim());
  enblad_marker.init(mesh.topology().dim());

  smoothed_cells.init(mesh.topology().dim());
  masked_vertices.init(0);
  for (CellIterator c(mesh); !c.end(); ++c)
  {
    Cell& cell = *c;
    smoothed_cells.set(cell.index(), true);
  }
  for (CellIterator c(mesh); !c.end(); ++c)
  {
    Cell& cell = *c;
    h0.set(cell, MeshQuality::myDiameter(cell));
    alpha_marker.set(cell, 0.0);
    enblad_marker.set(cell, 0.0);
  }

  if(!chkp.restart())
    shift();

  // Mark vertices that should not be affected by the mesh smoothing, i.e. boundary and solid vertices
  real boundary = 0.0;
  real solid = 0.0;
  uint number = 1;
  uint gi=0;
  for (VertexIterator vertex(mesh); !vertex.end(); ++vertex)
  {
    gi=(mesh.distdata().get_global(vertex->index(),0));
    alebool.vector().get(&boundary, number, &gi);
//    solidvertices.vector().get(&solid, number, &gi);
    if(boundary > 0.0 || solid > 0.0)
    {
      masked_vertices.set(vertex->index(), true);
    }
  }

  if(!chkp.restart()){
    for(int i = 0; i < 0; i++) 
    {
      qual.meshQuality();
      smoothMesh(false);
      qual.meshQuality();
    }
  }
  qual.meshQuality();

  mu_bar = qual.mu_min;

  if(dolfin::MPI::processNumber() == 0){

    std::string mean_pressure_file="mean_pressure_volume.m";
    mean_pressure_volume_File.open(mean_pressure_file.c_str(),ios_base::app);
    //std::string force_fname = "force_file.m";
    //    forceFile.open(force_fname.c_str(), ios_base::app);
    //std::string energy_fname = "energy_file.m";
    //    energyFile.open(energy_fname.c_str(), ios_base::app);
    std::string work_fname = "work_file.m";
    workFile.open(work_fname.c_str(), ios_base::app);

    if(!chkp.restart()){
      mean_pressure_volume_File<< "% time mean_pressure total_volume magnitude_inflow inflow_area mean_outflow max_outflow \n"; 
      mean_pressure_volume_File<< "time_pressure_volume = [\n";
      mean_pressure_volume_File.flush();
      //energyFile<< "data = [\n";
      //energyFile.flush();
      //workFile<< "data = [\n";
      //workFile.flush();
    }
  }

  ALESolver::savecoordinates(mesh, testmesh);


  message("total outflow number %f", total_outflow_parallel);
  //deformating so that heart can start with systole
  // double ms_since_cycle_start = 0;
  std::string Variable_fname = "variables.txt";
  if(!chkp.restart() && dolfin::MPI::processNumber() == 0){
    VariableFile.open(Variable_fname.c_str());
    VariableFile<<fix_point<<"\n";
    VariableFile<<fix_point_core<<"\n";
    VariableFile<<centrum[0]<<"\n";
    VariableFile<<centrum[1]<<"\n";
    VariableFile<<centrum[2]<<"\n";
    VariableFile<< obs_pos[0]<<"\n";
    VariableFile<<obs_pos[1]<<"\n";
    VariableFile<<obs_pos[2]<<"\n";
    VariableFile<<mitral_point<<"\n";
    VariableFile<<mitral_point_core<<"\n";
    VariableFile<< total_outflow_parallel<<"\n";
    VariableFile.close();
  }

  total_volume_ale = 0.0;
  real vol_core = 0.0;

  for (CellIterator cell(mesh); !cell.end(); ++cell)
    vol_core += cell->volume();
  MPI_Allreduce(&vol_core, &total_volume_ale, 1, MPI_DOUBLE, MPI_SUM, dolfin::MPI::DOLFIN_COMM);
  old_volume = total_volume_ale;
}
//-----------------------------------------------------------------------------
ALESolver::~ALESolver()
{
  FormIncinerationPlant(_a, _Lf, aC, LC, aS, LS, aGrad, LGrad, MeanP);
  delete[] c_indices;
  delete[] indices;

  if(mqual)
    delete mqual;
  if(smoother)
    delete smoother;
  if(lsmoother)
    delete lsmoother;
}
//-----------------------------------------------------------------------------
void ALESolver::computeXinc()
{
  Xinc.vector() = U.vector();
  Xinc.vector().apply();
  Xinc.sync_ghosts();

  Xinc.vector() += W0.vector();

  Xinc.vector() *= 0.5*k;
  Xinc.vector() += X0.vector();
  Xinc.vector().apply();
  Xinc.sync_ghosts();
}
//-----------------------------------------------------------------------------
void ALESolver::computeW()
{
  W.vector() = X.vector();
  W.vector().apply();
  W.sync_ghosts();
  W.vector() -= X0.vector();
  W.vector().apply();
  W.sync_ghosts();
  W.vector() /=k;
  W.vector().apply();
  W.sync_ghosts();
}
//-----------------------------------------------------------------------------
void ALESolver::save(Function& U, real t)
{  
  if(dolfin::MPI::processNumber() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

  message("Saving ALESolver");
  message("sample save outside %d",sample);  

  message("cfl %f at time %f", cfl, t); 
  if ( (sample == 0) || (t +1.0e-5) >= (T)*(real(sample)/real(no_samples))){
    if(true)
      ComputeCellQuality(true);
    Fake.vector() = U.vector();
    Fake.sync_ghosts();
    //create mesh filename
    positionshift(Fake,W, space_shift); // so that apex is fix point
    real value = 0.0;
    real bvalue = 0.0;
    uint number = 1;
    uint gi=0;
    std::stringstream mesh_number;
    message("sample save %d at time %f",sample, t);  
    mesh_number << std::setfill('0') << std::setw(6) << sample;  
    std::stringstream mesh_filename;
    mesh_filename << "mesh_file" << mesh_number.str() << ".bin" << std::ends;
    File mesh_file(mesh_filename.str());
    solutionfile<<output;
    mesh_file << mesh();


    //calculate mean Work/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    volume_pressure=0.0;
    volume_pressure=assembler->assemble(*MeanP);

    UFC ufc(a->form(), mesh(), a->dofMaps());
    Cell c(mesh(), 0);
    uint *idx  = new uint[nsd * local_dim];
    real *XX_block = new real[nsd * local_dim];  
    real mean = 0;
    real Mean = 0;
    real Max = 0;
    real max = 0;
    Mean_parallel = 0;
    Max_parallel = 0;
    MeshFunction<bool> used_vertex;
    used_vertex.init(mesh(),0);
    used_vertex = true;

    // Update the mesh
    for (CellIterator cell(mesh()); !cell.end(); ++cell)
    {
      ufc.update(*cell, mesh().distdata());
      (a->dofMaps())[0].tabulate_dofs(idx, ufc.cell, cell->index());

      Fake.vector().get(XX_block, nsd * local_dim, idx);

      uint j = 0;
      for(VertexIterator v(*cell); !v.end(); ++v)
      {
        Vertex& vertex = *v;
        bool check_used = used_vertex.get(vertex);
        gi=(mesh().distdata().get_global(vertex.index(),0));
        alesurface.vector().get(&value, number,&gi);
        mean = 0.0;
        if(value > WALL_BOUNDARY && value < INFLOW_BOUNDARY && check_used){
          {
            used_vertex.set(vertex, false);
            for(unsigned int i = 0; i < nsd; i++)
            {
              mean = mean+sqr(XX_block[i * local_dim + j]);
            }
            mean = sqrt(mean);
            max = mean;
            Mean =Mean+ mean;
            if(max>Max)
              Max = max;
          }
          j++;
        }
      }
    }
    MPI_Allreduce(&Max,&Max_parallel, 1, MPI_DOUBLE,MPI_MAX, dolfin::MPI::DOLFIN_COMM); 
    MPI_Allreduce(&Mean,&Mean_parallel, 1, MPI_DOUBLE,MPI_SUM, dolfin::MPI::DOLFIN_COMM); 

    message("mean parallel %f, %d", Mean_parallel, total_outflow_parallel);
    Mean_parallel = Mean_parallel/total_outflow_parallel;
    delete[] XX_block;
    delete[] idx;

    //TODO: calculate max diameter

    if(dolfin::MPI::processNumber() == 0)
    {
      mean_pressure_volume_File << t << "\t" << volume_pressure / total_volume_ale << "\t" << total_volume_ale <<
        "\t" << *mass_flow_rate << "\t" << total_area << "\t"<<total_volume_ale << "\t"<<Mean_parallel << "\t" << Max_parallel << "\n";
      mean_pressure_volume_File.flush();
    }

    for (uint i = 0; i < nsd; i++) 
      for (VertexIterator vertex(mesh()); !vertex.end(); ++vertex)
        vertex->x()[i] -= space_shift[i];
    chkp.write("primal", false, this->t-k, mesh(), func, vec,false);//check t+k       

    sample+=1;
  }

  if(sample%101 ==0){
    std::stringstream name_chkp; 
    name_chkp <<"Save"<<sample<<"_"; 
    chkp.write(name_chkp.str(), false, this->t-k, mesh(), func, vec,false);
  }

  if(dolfin::MPI::processNumber() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

}
//-----------------------------------------------------------------------------
void ALESolver::computeP()
{
  MPI::startTimer();
  assembler->assemble(Pb, *LC, reset_tensor);
  //  KrylovSolver solver(bicgstab, jacobi);
  KrylovSolver solver(bicgstab, default_pc);
  //KrylovSolver solver(gmres, bjacobi);
  //KrylovSolver solver(bicgstab, ilu);
  assembler->assemble(PM, *aC, reset_tensor);
  message("bc mom %d bc con %d", bc_mom.size(), bc_con.size());
  for (uint i = 0; i < bc_con.size(); i++)
    bc_con[i]->apply(PM, Pb, *aC);
  solver.solve(PM, Px, Pb);
  PM.mult(Px,Presidual);
  Presidual -= Pb;
  P.sync_ghosts();
  message("ComputeP took %f time",MPI::stopTimer());
}
//-----------------------------------------------------------------------------
// Copied from heart-valves
void ALESolver::computeS()
{
  //tic();
  int d = mesh().topology().dim();
  Sresidual = S.vector();

  ComputeVolInv();
  Stmp.zero();
  assembler->assemble(Sdot.vector(), *LS, reset_tensor);

  S.vector() = Sdot.vector();
  S.vector() += Sdot0.vector();

  S.vector() *= 0.5*k;
  S.vector() += S0.vector();
  real vonMises = 0.0;
  real wall_stress = 0.0;
  real *quality_block= new real[d*d];
  // FIXME: Zero out stress in fluid cells, why is this necessary?
  if(true)
  {
    int d = mesh().topology().dim();
    int N = mesh().numVertices();
    if(MPI::numProcesses() > 1)
      N = mesh().distdata().global_numVertices();
    int M = mesh().numCells();
    if(MPI::numProcesses() > 1)
      M = mesh().distdata().global_numCells();

    {
      UFC ufc(aS->form(), mesh(), aS->dofMaps());
      Cell c(mesh(), 0);
      uint local_dim = c.numEntities(0);
      uint *idx  = new uint[d * d * local_dim];
      uint *id  = new uint[d * d * local_dim];
      real *S_block = new real[d * d * local_dim];
      real Stress = 0.0;
      for (CellIterator cell(mesh()); !cell.end(); ++cell)
      {
        ufc.update(*cell, mesh().distdata());
        (aS->dofMaps())[0].tabulate_dofs(idx, ufc.cell, cell->index());
        S.vector().get(quality_block,d*d, idx);
        vonMises = 0.0;
        uint jj = 0;

        Point normal;
        Point SigmaN;
        wall_stress = 1.0e12;
//        meshf_WallStress.set(*cell, wall_stress);
//        meshf_TWallStress.set(*cell, wall_stress);
        Stress = 0.0;

        for(int l = 0; l< 3; l++)
          normal[l]=0.0;

/*        if(mark_stress.get(cell->index())>0)
        {
          for (FacetIterator fc(*cell); !fc.end(); ++fc){
            Stress = stress_facets.get(fc->index());
            if(Stress>0){
              uint counter = 0;
              Point q1, q2, q3;
              for(VertexIterator v(*fc); !v.end(); ++v){
                Point s(v->x()[0], v->x()[1], v->x()[2]);
                if (counter ==0)
                  q1 = s;
                else if (counter ==1)
                  q2=s;
                else if(counter ==2)
                  q3 = s;
                counter +=1;
              }
              Point v1 = q2-q1;
              Point v2 = q3-q1;
              Point v3 = v1.cross(v2);
              real normallength = v3.norm();
              normal = v3/normallength;
              //normal = cell->normal(fc->index());
              SigmaN[0]=quality_block[0]*normal[0]+quality_block[1]*normal[1]+quality_block[2]*normal[2];
              SigmaN[1]=quality_block[3]*normal[0]+quality_block[4]*normal[1]+quality_block[5]*normal[2];
              SigmaN[2]=quality_block[6]*normal[0]+quality_block[7]*normal[1]+quality_block[8]*normal[2];

              wall_stress = SigmaN.norm();
              meshf_WallStress.set(*cell, wall_stress);
              wall_stress =sqrt(SigmaN.dot(SigmaN)-sqr(SigmaN.dot(normal)));
              meshf_TWallStress.set(*cell, wall_stress);
            }
          }
        }*/


        for(int ii = 0; ii < d * d; ii++)
        {
          S_block[jj] = 0.0;
          id[jj++] = idx[ii];
          if(ii%4 == 0){
            vonMises += 0.0;
          }
          else
            vonMises += quality_block[ii]*quality_block[ii];
        }

        /* vonMises += sqr(quality_block[0]*quality_block[0]-(1/3)*(quality_block[0]*quality_block[0]+quality_block[4]*quality_block[4]+quality_block[8]*quality_block[8]));
           vonMises += sqr(quality_block[4]*quality_block[4]-(1/3)*(quality_block[0]*quality_block[0]+quality_block[4]*quality_block[4]+quality_block[8]*quality_block[8]));
           vonMises += sqr(quality_block[8]*quality_block[8]-(1/3)*(quality_block[0]*quality_block[0]+quality_block[4]*quality_block[4]+quality_block[8]*quality_block[8]));
           vonMises = sqrt(vonMises);*/
        vonMises += sqr(quality_block[0]-(1/3)*(quality_block[0]+quality_block[4]+quality_block[8]));
        vonMises += sqr(quality_block[4]-(1/3)*(quality_block[0]+quality_block[4]+quality_block[8]));
        vonMises += sqr(quality_block[8]-(1/3)*(quality_block[0]+quality_block[4]+quality_block[8]));
        vonMises = sqrt(vonMises);

        if(!solid_cells.get(*cell)){
          S.vector().set(S_block, jj, id);
          vonMises = 1.0e12;
        }
//        meshf_vonMises.set(*cell, vonMises);
      }

      S.vector().apply();
      delete[] S_block;
      delete[] idx;
      delete[] id;
      delete[] quality_block;
    }
  }

  Sresidual -= S.vector();

  real relincr = 0.0;
  if(S.vector().norm(l2) > 1.0e-8)
    relincr = Sresidual.norm(l2) / S.vector().norm(l2);

  incr += relincr;
}
//-----------------------------------------------------------------------------
void ALESolver::computeTripleDecomposition()
{
  ComputeVolInv();
  // Assembling L=inner(grad(u),v) outputs grad(u) directly, no need to solve anything
  assembler->assemble(gradU.vector(), *LGrad, reset_tensor);
  gradU.vector().apply();

  int d = mesh().topology().dim();
  UFC ufc(aGrad->form(), mesh(), aGrad->dofMaps());
  Cell c(mesh(), 0);
  uint local_dim = c.numEntities(0);
  uint *idx  = new uint[d * local_dim];
  real *gradU_block = new real[d * local_dim];
  uint global_index;
  real shear, strain, rotation;
  // Triple decomposition is computed on cell level
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    ufc.update(*cell, mesh().distdata());
    (aGrad->dofMaps())[0].tabulate_dofs(idx, ufc.cell, cell->index());
    gradU.vector().get(gradU_block, d*d, idx);
    global_index = mesh().distdata().get_cell_global(cell->index());
    // Compute the triple decomposition
    tripleDecomposition(gradU_block, &shear, &strain, &rotation);
    triple_shear.vector().set(&shear, 1, &global_index);
    triple_strain.vector().set(&strain, 1, &global_index);
    triple_rotation.vector().set(&rotation, 1, &global_index);
  }
  triple_shear.vector().apply();
  triple_shear.sync_ghosts();
  triple_strain.vector().apply();
  triple_strain.sync_ghosts();
  triple_rotation.vector().apply();
  triple_rotation.sync_ghosts();
  delete[] idx;
  delete[] gradU_block;
}
//-----------------------------------------------------------------------------
// Didn't find a better way to define this function. Should be possible to make
// it a static member function
int tripleSelectFunction(const double* wr, const double* wi)
{
  // Select eigenvalues with imaginary part equal to 0. These will be placed
  // top left in the Schur matrix
  return (std::abs(*wi) <= 1e-10);
}
//-----------------------------------------------------------------------------
void ALESolver::tripleDecomposition(real*& grad_u, real* shear, real* strain, real* rotation)
{
  int n = 3; // Order of the matrix A, here always 3

  // LAPACK function parameters
  char jobvs = 'N';                 // Compute Schur vectors ('V') or not ('N')
  char sort = 'S';                  // Sort eigenvalues ('S') or not ('N')
  std::vector<double> wr(n), wi(n); // Real and imaginary parts of eigenvalues
  int sdim;                         // Number of selected eigenvalues (ignored in this example)
  std::vector<double> vs(n * n);    // Schur vectors (ignored in this example)
  std::vector<double> work(8 * n);  // Workspace
  int lwork = 8 * n;                // Size of workspace
  std::vector<int> bwork(n);        // Boolean workspace
  int info;                         // Status indicator

  // Call LAPACK's dgees function for eigenvalue decomposition. Arguments:
  // JOBVS: compute Schur vectors ("V") or not ("N")
  // SORT: sort eigenvalues ("S") or not ("N")
  // SELECT: logical (?), how to sort the eigenvalues
  // N: order of the matrix A, here always 3
  // A: [in and out] the matrix A, replaced by T by dgees_
  // LDA: the other dimension of a, here always 3
  // SDIM: [out] number of eigenvalues for which SELECT is true
  // WR: [out] real part of eigenvalues
  // WI: [out] imaginary part of data
  // VS: [out] the U matrix
  // LDVS: leading dimension of Q, here always 3 (but typically unused)
  // WORK: [out] not sure what this is
  // LWORK: dimension of WORK, not sure what it is
  // BWORK: [out] logical (?), not sure what it is
  // INFO: [out] not sure what this is
  dgees_(&jobvs, &sort, tripleSelectFunction, &n, grad_u, &n, &sdim,
    wr.data(), wi.data(), vs.data(), &n, work.data(), &lwork, bwork.data(), &info);

  // Compute sh, el, rr
  *shear = std::sqrt(std::pow(grad_u[3], 2) + std::pow(grad_u[6], 2) + std::pow(grad_u[5] + grad_u[7], 2));
  *strain = std::sqrt(std::pow(grad_u[0], 2) + std::pow(grad_u[4], 2) + std::pow(grad_u[8], 2));
  *rotation = std::sqrt(2 * std::pow(std::min(std::abs(grad_u[5]), std::abs(grad_u[7])), 2));
}
//-----------------------------------------------------------------------------
// Copied from heart-valves
void ALESolver::ComputeVolInv()
{
  vol_invx.init(mesh().numCells());

  real* icvarr = new real[vol_invx.local_size()];

  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    icvarr[cell->index()] = 1.0 / (cell->volume());
  }
  vol_invx.set(icvarr);
  vol_invx.apply();

  delete[] icvarr;
}
//-----------------------------------------------------------------------------
void ALESolver::ComputeCellQuality(bool print_to_file)
{
  MeshFunction<real> cell_qual(mesh(), mesh().topology().dim());
  bool marked;
  real qq, qual;
  uint global_index = 0;
  real value = 1.0;
  uint num_rows = 1;
  for(CellIterator c(mesh()); !c.end(); ++c)
  {
    marked = false;
    qq = mqual->cellQuality(*c);
    qual = 1.0 / pow(qq, 2.0);
    cell_qual.set(*c, qual);
    global_index = mesh().distdata().get_cell_global(c->index());
    cell_qual_global.vector().set(&qual, 1, &global_index);
    // If cell quality is bad, check whether to make the cell solid
//    if(phase == CONTRACTION_PHASE && sample > 10 && qual > 5 && !solid_cells.get(*c) && !print_to_file)
    if(false)
    {
      // Only fluid cells that are adjacent to the original solid may be switched to solid
      for(VertexIterator v(*c); !v.end(); ++v)
      {
        if(solid_vertices(*v))
        {
          solid_cells.set(*c, true);
          marked = true;
          break;
        }
      }
      if(marked)
      {
        // Add new solids to solidvertices to make them visible in output
        for(VertexIterator v(*c); !v.end(); ++v)
        {
          global_index = mesh().distdata().get_global(v->index(), 0);
          output[2].first->vector().add(&value, num_rows, &global_index);
        }
      }
    }
  }
  cell_qual_global.vector().apply();
  cell_qual_global.sync_ghosts();

  if(false)
//  if(print_to_file)
  {
    File qual_file("cell_qual.pvd");
    qual_file.set_counter(sample);
    qual_file<<cell_qual;
  }
}
//-----------------------------------------------------------------------------
void ALESolver::shift()
{
  U0.vector()=U.vector();
  U0.sync_ghosts();
  W0.vector()=W.vector();
  W0.sync_ghosts();
}
//-----------------------------------------------------------------------------
void ALESolver::computeX(Function& XX)
{
  // Copy mesh coordinates into X array/function
  int d = mesh().topology().dim();
  UFC ufc(a->form(), mesh(), a->dofMaps());
  Cell c(mesh(), 0);
  uint local_dim = c.numEntities(0);
  uint *idx  = new uint[d * local_dim];
  uint *id  = new uint[d * local_dim];
  real *XX_block = new real[d * local_dim];  
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    ufc.update(*cell, mesh().distdata());
    (a->dofMaps())[0].tabulate_dofs(idx, ufc.cell, cell->index());

    uint ii = 0;
    uint jj = 0;    
    for(uint i = 0; i < d; i++) 
    {
      for(VertexIterator v(*cell); !v.end(); ++v, ii++) 
      {
        if (!mesh().distdata().is_ghost(v->index(), 0)) 
        {
          XX_block[jj] = v->x()[i];
          id[jj++] = idx[ii];
        }
      }
    }
    XX.vector().set(XX_block, jj, id);
  }
  XX.vector().apply();

  XX.sync_ghosts();

  delete[] XX_block;
  delete[] idx;
  delete[] id;
}
//-----------------------------------------------------------------------------
void ALESolver::deform(Function& XX)
{

  MeshGeometry& geometry = mesh().geometry();
  uint d = mesh().topology().dim();
  uint N = mesh().numVertices();
  if(MPI::numProcesses() > 1)
    N = mesh().distdata().global_numVertices();

  MeshFunction<bool> boundary_vertices(mesh(), 0);
  boundary_vertices = false;
  BoundaryMesh ib;
  ib.init_local(mesh());
  MeshFunction<dolfin::uint>* vertex_map_ib = ib.data().meshFunction("vertex map");
  real value = 0.0;
  uint number = 1;
  uint gi=0;
  for (VertexIterator vertex(ib); !vertex.end(); ++vertex){
    Vertex vb(mesh(),  vertex_map_ib->get(vertex->index()));
    gi=(mesh().distdata().get_global(vb.index(),0));
    alebool.vector().get(&value, number,&gi);
    if(value > 0.0){
      {
        boundary_vertices.set(vb.index(), true);
      }
    }
  }

  UFC ufc(a->form(), mesh(), a->dofMaps());
  Cell c(mesh(), 0);
  uint local_dim = c.numEntities(0);
  uint *idx  = new uint[d * local_dim];
  uint *id  = new uint[d * local_dim];
  real *XX_block = new real[d * local_dim];  

  // Update the mesh
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    ufc.update(*cell, mesh().distdata());
    (a->dofMaps())[0].tabulate_dofs(idx, ufc.cell, cell->index());

    XX.vector().get(XX_block, d * local_dim, idx);

    uint j = 0;
    for(VertexIterator v(*cell); !v.end(); ++v)
    {
      Vertex& vertex = *v;

      if(!boundary_vertices.get(vertex))
      {
        for(unsigned int i = 0; i < d; i++)
        {
          geometry.x(vertex.index(), i) = XX_block[i * local_dim + j];
        }
      }
      j++;
    }
  }

  delete[] XX_block;
  delete[] idx;
  delete[] id;

  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);
}
//-----------------------------------------------------------------------------
void ALESolver::deform_solid(Function& XX)
{
  MeshGeometry& geometry = mesh().geometry();

  uint d = mesh().topology().dim();
  uint N = mesh().numVertices();
  if(MPI::numProcesses() > 1)
    N = mesh().distdata().global_numVertices();

  UFC ufc(L->form(), mesh(), L->dofMaps());
  Cell c(mesh(), 0);
  uint local_dim = c.numEntities(0);
  uint *idx  = new uint[d * local_dim];
  uint *id  = new uint[d * local_dim];
  real *XX_block = new real[d * local_dim];
  real value = 0.0;
  uint number = 1;
  uint gi=0;
  // Update the mesh
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    ufc.update(*cell, mesh().distdata());
    (L->dofMaps())[0].tabulate_dofs(idx, ufc.cell, cell->index());

    XX.vector().get(XX_block, d * local_dim, idx);

    uint j = 0;
    for(VertexIterator v(*cell); !v.end(); ++v)
    {
      Vertex& vertex = *v;
      gi=mesh().distdata().get_global(vertex.index(),0);
      alebool.vector().get(&value, number,&gi);
      if((phase == EXPANSION_PHASE && solid_vertices.get(vertex) && value<1.0) ||
         (phase == CONTRACTION_PHASE && papillary_vertices.get(vertex) && value < 1.0))
//      if((time_since_cycle_start*1000.0 >= 5 && solid_vertices.get(vertex) && value<1.0) ||
//         (time_since_cycle_start*1000.0 < 5 && papillary_vertices.get(vertex) && value < 1.0))
      {
        for(unsigned int i = 0; i < d; i++)
        {
          geometry.x(vertex.index(), i) = XX_block[i * local_dim + j];
        }
      }
      j++;
    }
  }

  delete[] XX_block;
  delete[] idx;
  delete[] id;

  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);
}
//-----------------------------------------------------------------------------
void ALESolver::smoothMesh(bool adaptive)
{
  computeX(Xtmp2);
  qual.meshQuality();
  real q_before = qual.mu_min;
  MeshFunction<bool> smoothed(mesh(), mesh().topology().dim());

  smoothed = true;

  //ElasticSmoother smoother(mesh());
  if(!smoother)
    smoother = new ElasticSmoother(mesh());
  if(!lsmoother)
    lsmoother = new LaplacianSmoother(mesh());

  message("mu_bar :%f, %f, %f", mu_bar, 0.7*mu_bar,0.4*mu_bar);
  message("Mesh quality before Laplace: %g, time %f", qual.mu_min, t);

  bool did_smoothing = true;

  if(true)
  {
    bool reset_lsmoother = false;

    if(t == 0.0)
      reset_lsmoother = true;
    else if(check_restart){
      reset_lsmoother = true;
      check_restart = false;
    }
    reset_lsmoother = true;
    lsmoother->smooth(smoothed, masked_vertices, h0, &Wx, motionx, reset_lsmoother, d3);

    Xtmp.vector() = motionx;
    Xtmp.vector().apply();
    Xtmp.sync_ghosts();
    Xtmp.vector() *= k;
    Xtmp.vector() += Xtmp2.vector();
    Xtmp.vector().apply();
    Xtmp.sync_ghosts();
    deform(Xtmp);
    did_smoothing = true;
  }

  qual.meshQuality();
  message("Mesh quality after laplace: %g, time %f", qual.mu_min, t);
  Ela.vector().zero();

  if(true )
  {

    dolfin_set("ODE discrete tolerance", 1e-5);
    dolfin_set("ODE maximum iterations", 50);

    if(qual.mu_min < 0.5 * mu_bar)
    {
      dolfin_set("Smoother max time steps", 30);
      message("worst quality");
    }
    else if(qual.mu_min < 0.75 * mu_bar)
    {
      dolfin_set("Smoother max time steps", 20);
      message("improve quality");
    }
    else
    {
      dolfin_set("Smoother max time steps", 2);
      message("keep quality");
    }

    try
    {
      smoother->smooth(smoothed, masked_vertices, h0, Ela, smoothed_cells);
      did_smoothing = true;
    } catch (const std::runtime_error &e) {
      std::cerr << "Warning: Runtime error occurred during smoothing: " << e.what() << std::endl;
      did_smoothing = false;
    }

    if(!smoother->reset_tensor)
      smoother->J->zero();

    smooth_counter = 0;
  }

  smooth_counter++;

  Xtmp2.sync_ghosts();
  // Temporary test
  if(phase == EXPANSION_PHASE || t >= 0.8)
    deform_solid(Xtmp2);
}
//-----------------------------------------------------------------------------
void ALESolver::preparestep()
{
  message("");
  message("Entering ALESolver::preparestep at time %f", t);
  real time_phase =(t*1000)/sample_times[NO_SAMPLES];
  time_phase = time_phase + 1e-7;
  double l_period = floor(time_phase); //(double) l; 

  time_phase = t*1000.0-l_period*sample_times[NO_SAMPLES]+1e-7;


  if(l_period>1.0)
    tolerance = 1.0e-03;

  setParameters();
  //shift functions in time
  shift();
  /*  Array<MeshFunction<real>*> old_coords;

      for(uint i = 0; i < _mesh->topology().dim(); i++){
      old_coords.push_back(new MeshFunction<real>(mesh(),0));
      for (VertexIterator vertex(mesh()); !vertex.end(); ++vertex)
      old_coords[i]->set(vertex->index(),vertex->x()[i]);
      }*/

/*  // If sufficiently far into diastole, reset extra papillary muscle solid cells
  // The solver diverges if the extra solids are released directly at the start of
  // diastole, so it's better to do it later
  uint appropriate_frame_to_release = (uint)(iso_sys_dia[1] * 1.25);
  if((uint)time_phase == appropriate_frame_to_release)
  {
    message("Releasing newly marked solids at time %f in heart beat cycle.", time_phase);
    // Reset newly marked solids (contact cells)
    uint* id = new uint[4];
    UFC ufc(L->form(), mesh(), L->dofMaps());
    for(CellIterator cell(mesh()); !cell.end(); ++cell)
    {
      ufc.update(*cell, mesh().distdata());
      (this->L->dofMaps())[9].tabulate_dofs(id, ufc.cell, cell->index());
      solid_cells.set(*cell, original_solid_cells.get(*cell));
    }
  }
*/
/*  // Update marking of solid cells
  init_subdomain_function(porous_cells, phi_porous, 0.0, 1.0);
  init_subdomain_function(solid_cells, phi_solid, 0.0, 1.0);
  init_subdomain_function(solid_cells, mu, mu_s, mu_f);
  init_subdomain_function(solid_cells, rho, rho_s, rho_f);
*/
  // copied from heart-valves
  S0.vector() = S.vector();
  Sdot0.vector() = Sdot.vector();
  S0.sync_ghosts();
  Sdot0.sync_ghosts();

  computeX(X0);
  qual.meshQuality();
  message("Mesh quality before: %f", qual.mu_min);
  qual.disp();

  //move mesh 
  ALESolver::savecoordinates(mesh(), testmesh);

  if(t > 0.0)
  {
    mesh_deformer.Mupdate(t,alebool, testmesh);
    smoothMesh(true);
  }

  dolfin_set("ODE discrete tolerance", tolerance);
  dolfin_set("Krylov relative tolerance", 1e-9);//-9
  dolfin_set("Krylov absolute tolerance", 1e-20);//-20
  dolfin_set("ODE maximum iterations", 300);
  qual.meshQuality();

  message("Mesh quality after: %f", qual.mu_min);
  message("--------------------------------------------------");
  qual.disp();
  computeX(X);
  computeW();
  message("W0 norm: %f" ,W.vector().norm(linf));

  //calculate normal to outflow or inflow area
  // this part can be improved by iterating over inner_boundary instead of whole mesh
  real *ale_block = new real[nsd * local_dim * mesh().numCells()];
  uint *ale_indices = new uint[nsd * local_dim * mesh().numCells()];
  MeshFunction<bool> ale_vertex;
  ale_vertex.init(mesh(),0);
  ale_vertex = false;
  uint ri = 0;
  uint w_i = 0;

  real value =0.0;
  uint number = 1;
  uint gi=0;
  uint inflow_counter = 0; 

  for (uint i = 0; i < nsd; i++) 
    n_core_inflow[i] = 0.0;

  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    for (uint i = 0; i < nsd; i++) {
      for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
        if (!ale_vertex.get(*vertex) && !mesh().distdata().is_ghost(vertex->index(),0)) {//necessary to check if ghost? apply would overwrite it
          ale_block[w_i]=(node_normal.normal[i]).get(vertex->index());
          ale_indices[w_i++] = indices[ri];
          gi=(mesh().distdata().get_global(vertex->index(),0));
          alesurface.vector().get(&value, number,&gi);
          if(value > OUTFLOW_BOUNDARY){

            for (uint i = 0; i < nsd; i++)
              n_core_inflow[i] += (node_normal.normal[i]).get(vertex->index());
            inflow_counter +=1; 
          }
          if ( i == 2)
            ale_vertex.set(*vertex, true);	    
        }
        ri++;
      }
    }
  }
  normal_ale.vector().set(ale_block,w_i, ale_indices);
  normal_ale.vector().apply();
  normal_ale.sync_ghosts();

  real entry= 0.0; 
  total_Entry = 0.0; 
  for (uint i = 0; i < nsd; i++) {
    entry = n_core_inflow[i]; 
    MPI_Allreduce(&entry, &total_Entry, 1, MPI_DOUBLE, MPI_SUM, dolfin::MPI::DOLFIN_COMM);
    n_core_inflow[i] = total_Entry; 
  }

  total_counter = 0; 
  MPI_Allreduce(&inflow_counter, &total_counter, 1, MPI_INT, MPI_SUM, dolfin::MPI::DOLFIN_COMM);

  for (uint i = 0; i < nsd; i++) 
    n_core_inflow[i] = n_core_inflow[i]/total_counter;

  //change direction, fix me, should check direction of n but maybe not necessary since normal outwards
  for (uint i = 0; i < nsd; i++) 
    n_core_inflow[i] = n_core_inflow[i]-2*n_core_inflow[i]; 

  real n_core_norm = 0.0;
  for (uint i = 0; i < nsd; i++) 

    n_core_norm +=sqr(n_core_inflow[i]);
  n_core_norm =  sqrt(n_core_norm);
  *theta = acos(n_core_inflow[1]/n_core_norm);//y coordinate is height
  *phi = acos(n_core_inflow[0]/sqrt(sqr(n_core_inflow[0]) +sqr(n_core_inflow[2]))); 

  message("node x %f, y %f, z %f, theta %f, phi %f",  n_core_inflow[0],n_core_inflow[1],n_core_inflow[2],(180/M_PI)*(*theta), (180/M_PI)*acos(n_core_inflow[0]/sqrt(sqr(n_core_inflow[0]) +sqr(n_core_inflow[2]))));



  MPI_Status root_status;
  if(has_outflow){
    UFC ufc(L->form(), mesh(), L->dofMaps());
    value =0.0;
    real bvalue =0.0;
    number = 1;
    gi=0;
    uint *all_indices = new uint[DIM*local_dim];
    uint* vec_indices = new uint[DIM];
    real* n_core = new real[DIM];
    for (uint i = 0; i < nsd; i++) 
      n_core[i] = (node_normal.normal[i]).get(normal_index);

    for (CellIterator cell(mesh()); !cell.end(); ++cell)
    {  
      local_dim = cell->numEntities(0);
      ufc.update(*cell, mesh().distdata());            
      (L->dofMaps())[0].tabulate_dofs(all_indices, ufc.cell, cell->index()); 
      int j = 0;
      for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
        gi=(mesh().distdata().get_global(vertex->index(),0));
        alesurface.vector().get(&value, number,&gi);
        for (uint i = 0; i < nsd; i++)
          vec_indices[i] = all_indices[j+local_dim*i];	
        if(value > INFLOW_BOUNDARY){
          normal_ale.vector().set(n_core,DIM, vec_indices);
        }
        j++;
      }
    }
  }

  message("ALESolver::preparestep intermediate");

  // Calculate volume, inflow area, and inflow center of the heart at current time
  // TODO: subroutine

  normal_ale.vector().apply(); 
  normal_ale.sync_ghosts();
  area = 0.0;
  total_volume_ale = 0.0;
  real vol_core = 0.0;
  total_area = 0.0;
  BoundaryMesh bmesh(mesh());
  MeshFunction<dolfin::uint>* cell_map_bm = bmesh.data().meshFunction("cell map");

  for (CellIterator cell(mesh()); !cell.end(); ++cell)
    vol_core += cell->volume();

  real inflow_center_local[nsd]; // Frida
  for(uint i = 0; i < nsd; i++)
  {
    inflow_center_local[i] = 0.0;
  }

  //if(phase == EXPANSION_PHASE) //Frida
  //{ 

  if(bmesh.numCells()) 
  {
    for (CellIterator facet(bmesh); !facet.end(); ++facet) 
    {
      if(sub_domains_facets_ale.get(cell_map_bm->get(facet->index())) == INFLOW_BOUNDARY)
      {
        real facet_area = facet->volume();
        area += facet_area;

        for(uint i = 0; i < nsd; i++) // Frida
        {
          Point centroid = facet->midpoint();
          inflow_center_local[i] += facet_area * centroid[i];
        }
      }
    }
  }
  //}

  MPI_Allreduce(&vol_core, &total_volume_ale, 1, MPI_DOUBLE, MPI_SUM, dolfin::MPI::DOLFIN_COMM);
  MPI_Allreduce(&area, &total_area, 1, MPI_DOUBLE, MPI_SUM, dolfin::MPI::DOLFIN_COMM);


  // Inflow center
  real inflow_center[3];
  // Calculate center of mass of the inflow triangles
  MPI_Allreduce(&inflow_center_local[0], inflow_center, nsd, MPI_DOUBLE, MPI_SUM,
      dolfin::MPI::DOLFIN_COMM); // Frida

  for(uint i = 0; i < nsd; i++) // Frida
  {
    *(inflow_center + i) /= total_area;
  } 

  if(dolfin::MPI::processNumber() == 0)
  {
    FILE *fp;
    fp = fopen("inflow_center_old.txt", "ab");

    fprintf(fp, "%.6e %.6e %.6e %.6e\n", t,
        inflow_center[0], inflow_center[1], inflow_center[2]);

    fclose(fp);
  }


  // Mass flow rate
  if(old_volume > total_volume_ale){
    *mass_flow_rate = 0;
  }
  else {
    *mass_flow_rate = (fabs(old_volume - total_volume_ale)) / k; // (k * total_area);
  }


  // Update previous time step volume
  old_volume = total_volume_ale;

  //  for (uint i = 0; i < _mesh->topology().dim(); ++i)
  //delete old_coords[i];
  delete[] ale_indices;
  delete[] ale_block;

  message("Leaving ALESolver::preparestep");

}
//-----------------------------------------------------------------------------
void ALESolver::prepareiteration()
{
  computeXinc();
  if(phase == EXPANSION_PHASE || t >= 0.8)
    deform_solid(Xinc);
  computeX(X);
  computeW();

  computeMean(mesh(), Um, U);
  computeMean(mesh(), Wm, W);
  computeStabilization(mesh(), U, W, k,
      d1x, d2x,d3x);
  computeP();
  if(phase == EXPANSION_PHASE || t >= 0.8)
    computeS();
  reassemble = true;
}
//-----------------------------------------------------------------------------
void ALESolver::u0()
{
  if(!chkp.restart()){
    U.vector().zero();
    P.vector().zero();
    W.vector().zero();
    S.vector().zero();
    Sdot.vector().zero();
    gradU.vector().zero();
  }

  d1.vector().zero();
  d2.vector().zero();
  alpha.vector().zero();
  enblad.vector().zero();
  Fake.vector().zero();
  dtu.vector().zero();

}
//-----------------------------------------------------------------------------
/* Compute least-squares stabilizing terms: 
 *	
 * if  h/nu > 1 or ny < 10^-10
 *	 d1 = C1 * ( 0.5 / sqrt( 1/k^2 + |U|^2/h^2 ) )   
 *	 d2 = C2 * h 
 * else 
 *	 d1 = C1 * h^2  
 *	 d2 = C2 * h^2  
 */

void ALESolver::computeStabilization(Mesh& mesh, Function& w, Function& wmesh, real k, 
    Vector& d1vector, Vector& d2vector,
    Vector& d3vector)
{
  // Compute least-squares stabilizing terms: 
  //
  // if  h/nu > 1 or ny < 10^-10
  //   d1 = C1 * ( 0.5 / sqrt( 1/k^2 + |U-W|^2/h^2 ) )   
  //   d2 = C2 * h 
  // else 
  //   d1 = C1 * h^2  
  //   d2 = C2 * h^2  
  /*
     normw = sqrt(normw);

     or(uint i =0; i < (3 * local_dim) ; i++, wp += local_dim) 
     normw += sqr( (*(wp) + *(wp + 1) + *(wp + 2) + *(wp + 3)) / local_dim);    
     normw = sqrt(normw);
   */

  real nu = mu_f/rho_f;

  real C1 = 4.0;

  real C2 = 2.0;

  real C3 = 1.0;

  real normw; 
  real *d1_block = new real[mesh.numCells()];
  real *d2_block = new real[mesh.numCells()];
  real *d3_block = new real[mesh.numCells()];
  uint *rows = new uint[mesh.numCells()];
  real *w_block = new real[nsd * local_dim * mesh.numCells()];
  real *wmesh_block = new real[nsd * local_dim * mesh.numCells()];
  w.vector().get(w_block, nsd*local_dim * mesh.numCells(), indices);
  wmesh.vector().get(wmesh_block, nsd*local_dim * mesh.numCells(), indices);
  real *wp = &w_block[0];
  real *wpmesh = &wmesh_block[0];
  uint ci = 0;
  real tmp = 0.0;
  if(!indices) {
    error("indices not initialized for Stabilization");
  }
  real tmp_u = 0.0; 
  real normw_u = 0.0; 

  for (CellIterator cell(mesh); !cell.end(); ++cell)
  {
    normw = 0.0; 
    normw_u = 0.0; 

    for(uint i =0; i < nsd ; i++) {
      tmp = 0.0;
      tmp_u = 0.0;

      tmp_u +=*wp;  
      tmp += *(wp++) - *(wpmesh++);


      tmp_u +=*wp; 
      tmp += *(wp++) - *(wpmesh++);

      tmp_u +=*wp; 
      tmp += *(wp++) - *(wpmesh++);

      tmp_u +=*wp; 
      tmp += *(wp++) - *(wpmesh++);      

      normw += sqr( tmp/4.0 );
      normw_u += sqr(tmp_u/4.0);
    }


    normw = sqrt(normw);
    normw_u = sqrt(normw_u); 
    real h = (*cell).diameter();

    uint cid = 0;
    if ( MPI::numProcesses() > 1) 
      cid = mesh.distdata().get_cell_global((*cell).index());
    else 
      cid = (*cell).index();

    if (true || ((h/nu) > 1.0) || (nu < 1.0e-10) ){
      d1_block[ci] = C1 * (0.5 / sqrt(sqr(cfl)/sqr(k) + sqr(normw/h)));//
      d2_block[ci] = C2 * h*normw_u;
      d3_block[ci] = 1.0; //normw;
    } 
    else {
      message("diffusion dominated");
      d1_block[ci] = C1 * sqr(h);
      d2_block[ci] = C2 * sqr(h);
    }	
    rows[ci++] = cid;     
  }


  d1vector.set(d1_block, mesh.numCells(), rows);
  d2vector.set(d2_block, mesh.numCells(), rows);
  d3vector.set(d3_block, mesh.numCells(), rows);

  d1vector.apply();
  d2vector.apply();
  d3vector.apply();

  delete[] d1_block;
  delete[] d2_block;
  delete[] d3_block;
  delete[] rows;
  delete[] w_block;
  delete[] wmesh_block;
}
//-----------------------------------------------------------------------------
void ALESolver::computeMean(Mesh& mesh, Function& vmean, Function& v)
{
  real *vc_block = new real[nsd * local_dim * mesh.numCells()];
  real *vm_block = new real[nsd*mesh.numCells()];
  v.vector().get(vc_block, nsd * local_dim * mesh.numCells(), indices);

  uint mi = 0;
  real cellmean = 0.0;  
  uint ri = 0;
  for (CellIterator c(mesh); !c.end(); ++c)
  {
    for (uint i = 0; i < nsd; i++) {
      cellmean = 0.0;
      for (VertexIterator n(*c); !n.end(); ++n)
        cellmean += vc_block[ri++];
      cellmean /= c->numEntities(0);
      vm_block[mi++] = cellmean;

    } 
  }
  vmean.vector().set(vm_block,nsd * mesh.numCells(), c_indices);
  vmean.sync_ghosts();
  delete[] vc_block;
  delete[] vm_block;
}

//-----------------------------------------------------------------------------
void ALESolver::setParameters()
{
  dolfin_set("ODE method", "cg");
  dolfin_set("ODE order", 1);
  dolfin_set("ODE tolerance", 1.0e-02);
  dolfin_set("ODE discrete tolerance", tolerance);//-02
  dolfin_set("ODE implicit", true);
  dolfin_set("ODE nonlinear solver", "newton");
  dolfin_set("ODE linear solver", "iterative");
  dolfin_set("ODE matrix-free jacobian", false);
  dolfin_set("ODE M matrix constant", true);
  dolfin_set("ODE save solution", false);
  dolfin_set("ODE monitor convergence", true);
  dolfin_set("ODE fixed time step", true);
  dolfin_set("ODE initial time step", k);
  dolfin_set("ODE maximum time step", k);
  dolfin_set("ODE maximum iterations", 300);
  dolfin_set("Krylov relative tolerance", 1e-9);//-9
  dolfin_set("Krylov absolute tolerance", 1e-20);//-20
}
/*//-----------------------------------------------------------------------------
void ALESolver::ComputeVolInv(Mesh& mesh, Function& volume)
{
  double vol_per_core = 0.0;
  total_volume_ale = 0.0;
  for (CellIterator cell(mesh); !cell.end(); ++cell)
    vol_per_core += cell->volume();
  MPI_Allreduce(&vol_per_core, &total_volume_ale, 1, MPI_DOUBLE, MPI_SUM, dolfin::MPI::DOLFIN_COMM);
  real* vm_block= new real[mesh.numCells()];
  uint mi=0;
  uint* rows= new uint[mesh.numCells()];
  for (CellIterator cell(mesh); !cell.end(); ++cell){
    vm_block[mi] =1.0/vol_per_core;
    rows[mi++]=mesh.distdata().get_cell_global((*cell).index());
  }

  volume.vector().set(vm_block,mesh.numCells(), rows);
  volume.vector().apply();

  delete[] rows;
  delete[] vm_block;
}*/
//-----------------------------------------------------------------------------
void ALESolver::definedofs(Form& form){

  UFC ufc(form.form(), mesh(), form.dofMaps());
  nsd = mesh().topology().dim(); 

  Cell c(mesh(), 0);
  local_dim = c.numEntities(0);
  if(!indices) {
    indices = new uint[nsd * local_dim * mesh().numCells()];

    uint *ip = &indices[0];    
    for (CellIterator cell(mesh()); !cell.end(); ++cell)
    {      
      ufc.update(*cell, mesh().distdata());            
      (form.dofMaps())[0].tabulate_dofs(ip, ufc.cell, cell->index());            
      ip += nsd * local_dim;      
    }
  }

  if(!c_indices) {
    c_indices = new uint[nsd * mesh().numCells()];
    uint *cip = &c_indices[0];
    for(CellIterator c(mesh()); !c.end(); ++c) {
      ufc.update(*c, mesh().distdata());
      (form.dofMaps())[3].tabulate_dofs(cip, ufc.cell, c->index());
      cip += nsd;
    }
  }
}

void ALESolver::computeEnblad() {
  BoundaryMesh boundary_mesh_enblad;
  boundary_mesh_enblad.init(mesh());
  enblad.vector().zero(); 

  /* File for storing vertex coordinates (one per processor)
  std::stringstream filename;
  filename << "enblad_proc_" << dolfin::MPI::processNumber() << "_time_" << std::fixed << std::setprecision(6) << t << ".txt";
  FILE* fp = fopen(filename.str().c_str(), "w");
  */
  
  // Initialize all cell markers to zero
  for (CellIterator c(mesh()); !c.end(); ++c) {
    Cell& cell = *c;
    enblad_marker.set(cell, 0.0);
  }

  // Use MeshFunctions to track marked cells for each pass
  MeshFunction<bool> first_pass_cells(mesh(), mesh().topology().dim());
  MeshFunction<bool> second_pass_cells(mesh(), mesh().topology().dim());
  MeshFunction<bool> third_pass_cells(mesh(), mesh().topology().dim());
  MeshFunction<bool> all_marked_cells(mesh(), mesh().topology().dim());
  first_pass_cells = false;
  second_pass_cells = false;
  third_pass_cells = false;
  all_marked_cells = false;

  // Initialize counter for marked cells
  uint tetrahedra_count = 0;

  if(boundary_mesh_enblad.numCells()) {
    real value = 0.0;
    uint number = 1;
    uint gi = 0;
    
    // Get the mappings between boundary mesh and main mesh
    MeshFunction<dolfin::uint>* cell_map_enblad = boundary_mesh_enblad.data().meshFunction("cell map");
    MeshFunction<dolfin::uint>* vertex_map_enblad = boundary_mesh_enblad.data().meshFunction("vertex map");

    // Array to store cell values before applying to function
    real *enblad_block = new real[mesh().numCells()];
    memset(enblad_block, 0.0, mesh().numCells()*sizeof(real));

    // Only process during contraction or expansion phases
    if(phase == CONTRACTION_PHASE || phase == EXPANSION_PHASE) {
      // First pass: mark the original cells (same for both phases)
      for (CellIterator facet(boundary_mesh_enblad); !facet.end(); ++facet) {
        // Get the corresponding facet in the main mesh
        Facet fc(mesh(), cell_map_enblad->get(facet->index()));
        
        // Get the cell connected to this facet
        Cell cc(mesh(), fc.entities(mesh().topology().dim())[0]);
        
        // Skip if this cell has already been marked
        if(first_pass_cells.get(cc.index()))
          continue;
          
        // Count vertices by boundary type
        int wall_vertex_count = 0;
        int inflow_outflow_count = 0;
        int num_vertices = 0;
        
        // Examine each vertex of the facet
        for (VertexIterator v(*facet); !v.end(); ++v) {
          num_vertices++;
          Vertex vb(mesh(), vertex_map_enblad->get(v->index()));
          gi = (mesh().distdata().get_global(vb.index(), 0));
          alesurface.vector().get(&value, number, &gi);
          
          if ((int)value == WALL_BOUNDARY) {
            wall_vertex_count++;
          } else if ((int)value == INFLOW_BOUNDARY || (int)value == OUTFLOW_BOUNDARY) {
            inflow_outflow_count++;
          }
        }
        
        // Only mark cells where all vertices of the facet are wall (1)
        // and none are inflow/outflow
        if (wall_vertex_count == num_vertices && inflow_outflow_count == 0) {
          // Only mark if it's in the fluid domain (not solid)
          if (!solid_cells.get(cc)) {
            // Use different marker values based on phase
            real marker_value = (phase == CONTRACTION_PHASE) ? 2.0 : 1.0;
            enblad_marker.set(cc.index(), marker_value);
            enblad_block[cc.index()] = marker_value;
            first_pass_cells.set(cc.index(), true);
            all_marked_cells.set(cc.index(), true);
            
            /* Write cell info to file
            fprintf(fp, "Marked Cell %d (Global ID: %d):\n", 
                    cc.index(), mesh().distdata().get_cell_global(cc.index()));
          
            // Write vertex coordinates to file
            int vertex_count = 0;
            for (VertexIterator vertex(cc); !vertex.end(); ++vertex) {
              fprintf(fp, "  Vertex %d: (%.6f, %.6f, %.6f)\n",
                    vertex_count++,
                    vertex->x()[0],
                    vertex->x()[1],
                    vertex->x()[2]);
            }
            */
            tetrahedra_count++;
          }
        }
      }

      if (phase == CONTRACTION_PHASE) {
        // SYSTOLE (CONTRACTION PHASE) PROCESSING
        
        // Second pass: mark cells adjacent to first pass cells with y < 0.73
        for (CellIterator c(mesh()); !c.end(); ++c) {
          Cell& cell = *c;
          
          // Skip if already marked or if it's a solid cell
          if (all_marked_cells.get(cell) || solid_cells.get(cell))
            continue;

          // Check if this cell is adjacent to any first pass cell
          bool is_adjacent_to_first_pass = false;
          bool has_inflow_outflow = false;

          // Check all vertices of this cell
          for (VertexIterator v(cell); !v.end(); ++v) {
            gi = (mesh().distdata().get_global(v->index(), 0));
            alesurface.vector().get(&value, number, &gi);
            
            // Check if vertex is on inflow/outflow boundary
            if ((int)value == INFLOW_BOUNDARY || (int)value == OUTFLOW_BOUNDARY) {
              has_inflow_outflow = true;
              break;
            }

            // Check if vertex is shared with any first pass cell
            for (CellIterator neighbor(*v); !neighbor.end(); ++neighbor) {
              if (first_pass_cells.get(*neighbor)) {
                is_adjacent_to_first_pass = true;
                break;
              }
            }
            if (is_adjacent_to_first_pass) break;
          }

          // Get cell midpoint for y-coordinate check
          Point midpoint = cell.midpoint();
          
          // Mark the cell if it's adjacent to a first pass cell, has no inflow/outflow nodes,
          // and its y-coordinate is below 0.73
          if (is_adjacent_to_first_pass && !has_inflow_outflow && midpoint[1] < 0.73) {
            enblad_marker.set(cell.index(), 2.0);
            enblad_block[cell.index()] = 2.0;
            second_pass_cells.set(cell.index(), true);
            all_marked_cells.set(cell.index(), true);
            
            /*
            // Write adjacent cell info to file
            fprintf(fp, "Marked Second Pass Cell %d (Global ID: %d) y=%.6f:\n", 
                    cell.index(), mesh().distdata().get_cell_global(cell.index()), midpoint[1]);
          
            // Write vertex coordinates to file
            int vertex_count = 0;
            for (VertexIterator vertex(cell); !vertex.end(); ++vertex) {
              fprintf(fp, "  Vertex %d: (%.6f, %.6f, %.6f)\n",
                    vertex_count++,
                    vertex->x()[0],
                    vertex->x()[1],
                    vertex->x()[2]);
            }
            */
            tetrahedra_count++;
          }
        }
        
        // Third pass: mark cells adjacent to second pass cells with y < 0.47
        for (CellIterator c(mesh()); !c.end(); ++c) {
          Cell& cell = *c;
          
          // Skip if already marked or if it's a solid cell
          if (all_marked_cells.get(cell) || solid_cells.get(cell))
            continue;

          // Variables to track adjacent second pass cells
          bool is_adjacent_to_second_pass = false;
          bool adjacent_second_pass_below_threshold = false;
          bool has_inflow_outflow = false;

          // Check all vertices of this cell
          for (VertexIterator v(cell); !v.end(); ++v) {
            gi = (mesh().distdata().get_global(v->index(), 0));
            alesurface.vector().get(&value, number, &gi);
            
            // Check if vertex is on inflow/outflow boundary
            if ((int)value == INFLOW_BOUNDARY || (int)value == OUTFLOW_BOUNDARY) {
              has_inflow_outflow = true;
              break;
            }

            // Check if vertex is shared with any second pass cell
            for (CellIterator neighbor(*v); !neighbor.end(); ++neighbor) {
              if (second_pass_cells.get(*neighbor)) {
                is_adjacent_to_second_pass = true;
                
                // Check if the second pass cell has y < 0.47
                Point neighbor_midpoint = neighbor->midpoint();
                if (neighbor_midpoint[1] < 0.47) {
                  adjacent_second_pass_below_threshold = true;
                  break;
                }
              }
            }
            if (adjacent_second_pass_below_threshold) break;
          }

          // Mark the cell if it's adjacent to a second pass cell with y < 0.47
          // and has no inflow/outflow nodes
          if (is_adjacent_to_second_pass && adjacent_second_pass_below_threshold && !has_inflow_outflow) {
            enblad_marker.set(cell.index(), 2.0);
            enblad_block[cell.index()] = 2.0;
            all_marked_cells.set(cell.index(), true);
            
            /* Write third pass cell info to file
            Point midpoint = cell.midpoint();
            fprintf(fp, "Marked Third Pass Cell %d (Global ID: %d) y=%.6f:\n", 
                    cell.index(), mesh().distdata().get_cell_global(cell.index()), midpoint[1]);
          
            // Write vertex coordinates to file
            int vertex_count = 0;
            for (VertexIterator vertex(cell); !vertex.end(); ++vertex) {
              fprintf(fp, "  Vertex %d: (%.6f, %.6f, %.6f)\n",
                    vertex_count++,
                    vertex->x()[0],
                    vertex->x()[1],
                    vertex->x()[2]);
            }
            */
            tetrahedra_count++;
          }
        }
      }
      else if (phase == EXPANSION_PHASE) {
        // DIASTOLE (EXPANSION PHASE) PROCESSING
        
        // Second pass: mark cells adjacent to first pass cells (no coordinate restriction)
        for (CellIterator c(mesh()); !c.end(); ++c) {
          Cell& cell = *c;
          
          // Skip if already marked or if it's a solid cell
          if (all_marked_cells.get(cell) || solid_cells.get(cell))
            continue;

          // Check if this cell is adjacent to any first pass cell
          bool is_adjacent_to_first_pass = false;
          bool has_inflow_outflow = false;

          // Check all vertices of this cell
          for (VertexIterator v(cell); !v.end(); ++v) {
            gi = (mesh().distdata().get_global(v->index(), 0));
            alesurface.vector().get(&value, number, &gi);
            
            // Check if vertex is on inflow/outflow boundary
            if ((int)value == INFLOW_BOUNDARY || (int)value == OUTFLOW_BOUNDARY) {
              has_inflow_outflow = true;
              break;
            }

            // Check if vertex is shared with any first pass cell
            for (CellIterator neighbor(*v); !neighbor.end(); ++neighbor) {
              if (first_pass_cells.get(*neighbor)) {
                is_adjacent_to_first_pass = true;
                break;
              }
            }
            if (is_adjacent_to_first_pass) break;
          }
          
          // Mark the cell if it's adjacent to a first pass cell and has no inflow/outflow nodes
          if (is_adjacent_to_first_pass && !has_inflow_outflow) {
            enblad_marker.set(cell.index(), 1.0);
            enblad_block[cell.index()] = 1.0;
            second_pass_cells.set(cell.index(), true);
            all_marked_cells.set(cell.index(), true);
            
            /* Write adjacent cell info to file
            Point midpoint = cell.midpoint();
            fprintf(fp, "Marked Second Pass Cell %d (Global ID: %d) y=%.6f:\n", 
                    cell.index(), mesh().distdata().get_cell_global(cell.index()), midpoint[1]);
          
            // Write vertex coordinates to file
            int vertex_count = 0;
            for (VertexIterator vertex(cell); !vertex.end(); ++vertex) {
              fprintf(fp, "  Vertex %d: (%.6f, %.6f, %.6f)\n",
                    vertex_count++,
                    vertex->x()[0],
                    vertex->x()[1],
                    vertex->x()[2]);
            }
            */
            tetrahedra_count++;
          }
        }
        
        // Third pass: mark cells adjacent to second pass cells with y < 0.73
        for (CellIterator c(mesh()); !c.end(); ++c) {
          Cell& cell = *c;
          
          // Skip if already marked or if it's a solid cell
          if (all_marked_cells.get(cell) || solid_cells.get(cell))
            continue;

          // Variables to track adjacent second pass cells
          bool is_adjacent_to_second_pass = false;
          bool has_inflow_outflow = false;

          // Check all vertices of this cell
          for (VertexIterator v(cell); !v.end(); ++v) {
            gi = (mesh().distdata().get_global(v->index(), 0));
            alesurface.vector().get(&value, number, &gi);
            
            // Check if vertex is on inflow/outflow boundary
            if ((int)value == INFLOW_BOUNDARY || (int)value == OUTFLOW_BOUNDARY) {
              has_inflow_outflow = true;
              break;
            }

            // Check if vertex is shared with any second pass cell
            for (CellIterator neighbor(*v); !neighbor.end(); ++neighbor) {
              if (second_pass_cells.get(*neighbor)) {
                is_adjacent_to_second_pass = true;
                break;
              }
            }
            if (is_adjacent_to_second_pass) break;
          }

          // Get cell midpoint for y-coordinate check
          Point midpoint = cell.midpoint();
          
          // Mark the cell if it's adjacent to a second pass cell, has no inflow/outflow nodes,
          // and its y-coordinate is below 0.73
          if (is_adjacent_to_second_pass && !has_inflow_outflow && midpoint[1] < 0.73) {
            enblad_marker.set(cell.index(), 1.0);
            enblad_block[cell.index()] = 1.0;
            third_pass_cells.set(cell.index(), true);
            all_marked_cells.set(cell.index(), true);
            
            /* Write third pass cell info to file
            fprintf(fp, "Marked Third Pass Cell %d (Global ID: %d) y=%.6f:\n", 
                    cell.index(), mesh().distdata().get_cell_global(cell.index()), midpoint[1]);
          
            // Write vertex coordinates to file
            int vertex_count = 0;
            for (VertexIterator vertex(cell); !vertex.end(); ++vertex) {
              fprintf(fp, "  Vertex %d: (%.6f, %.6f, %.6f)\n",
                    vertex_count++,
                    vertex->x()[0],
                    vertex->x()[1],
                    vertex->x()[2]);
            }
            */
            tetrahedra_count++;
          }
        }
        
        // Fourth pass: mark cells adjacent to third pass cells with y < 0.47
        for (CellIterator c(mesh()); !c.end(); ++c) {
          Cell& cell = *c;
          
          // Skip if already marked or if it's a solid cell
          if (all_marked_cells.get(cell) || solid_cells.get(cell))
            continue;

          // Variables to track adjacent third pass cells
          bool is_adjacent_to_third_pass = false;
          bool adjacent_third_pass_below_threshold = false;
          bool has_inflow_outflow = false;

          // Check all vertices of this cell
          for (VertexIterator v(cell); !v.end(); ++v) {
            gi = (mesh().distdata().get_global(v->index(), 0));
            alesurface.vector().get(&value, number, &gi);
            
            // Check if vertex is on inflow/outflow boundary
            if ((int)value == INFLOW_BOUNDARY || (int)value == OUTFLOW_BOUNDARY) {
              has_inflow_outflow = true;
              break;
            }

            // Check if vertex is shared with any third pass cell
            for (CellIterator neighbor(*v); !neighbor.end(); ++neighbor) {
              if (third_pass_cells.get(*neighbor)) {
                is_adjacent_to_third_pass = true;
                
                // Check if the third pass cell has y < 0.47
                Point neighbor_midpoint = neighbor->midpoint();
                if (neighbor_midpoint[1] < 0.47) {
                  adjacent_third_pass_below_threshold = true;
                  break;
                }
              }
            }
            if (adjacent_third_pass_below_threshold) break;
          }

          // Mark the cell if it's adjacent to a third pass cell with y < 0.47
          // and has no inflow/outflow nodes
          if (is_adjacent_to_third_pass && adjacent_third_pass_below_threshold && !has_inflow_outflow) {
            enblad_marker.set(cell.index(), 1.0);
            enblad_block[cell.index()] = 1.0;
            all_marked_cells.set(cell.index(), true);
            
            /* Write fourth pass cell info to file
            Point midpoint = cell.midpoint();
            fprintf(fp, "Marked Fourth Pass Cell %d (Global ID: %d) y=%.6f:\n", 
                    cell.index(), mesh().distdata().get_cell_global(cell.index()), midpoint[1]);
          
            // Write vertex coordinates to file
            int vertex_count = 0;
            for (VertexIterator vertex(cell); !vertex.end(); ++vertex) {
              fprintf(fp, "  Vertex %d: (%.6f, %.6f, %.6f)\n",
                    vertex_count++,
                    vertex->x()[0],
                    vertex->x()[1],
                    vertex->x()[2]);
            }
            */
            tetrahedra_count++;
          }
        }
      }
    }
    
    // Apply the calculated values to the function
    enblad.vector().set(enblad_block);
    delete[] enblad_block;
  }

  /* Close the file
  fclose(fp);
  */
  
  // Finalize the function vector
  enblad.vector().apply();
  enblad.sync_ghosts();
  
  // Collect counts across all processes
  uint global_tetrahedra_count = 0;
  MPI_Allreduce(&tetrahedra_count, &global_tetrahedra_count, 1, MPI_UNSIGNED, MPI_SUM, dolfin::MPI::DOLFIN_COMM);
  
  // Report the total number of marked cells
  if(dolfin::MPI::processNumber() == 0) {
    message("Enblad marked tetrahedra: %d", global_tetrahedra_count);
  }
}

// //-----------------------------------------------------------------------------
// void ALESolver::computeAlpha(MeshFunction<dolfin::uint>& sub_domains_nodes){
//   BoundaryMesh boundary_mesh_alpha;
//   boundary_mesh_alpha.init(mesh());
//   alpha.vector().zero(); 
//   for (CellIterator c(mesh()); !c.end(); ++c)
//     {
//       Cell& cell = *c;
//       alpha_marker.set(cell, 0.0);
//     }

//   if(boundary_mesh_alpha.numCells()){
//     real value = 0.0;
//     uint number = 1;
//     uint gi=0;
//     MeshFunction<dolfin::uint>* cell_map_alpha = boundary_mesh_alpha.data().meshFunction("cell map");
//     MeshFunction<dolfin::uint>* vertex_map_alpha = boundary_mesh_alpha.data().meshFunction("vertex map");

//     real *alpha_block= new real[mesh().numCells()];
//     memset(alpha_block, 0.0, mesh().numCells()*sizeof(real));

//     if(phase == CONTRACTION_PHASE) {
//       for (VertexIterator v(boundary_mesh_alpha); !v.end(); ++v){
// 	Vertex vb(mesh(),  vertex_map_alpha->get(v->index()));
// 	gi=(mesh().distdata().get_global(vb.index(),0));
// 	alesurface.vector().get(&value, number,&gi);
//        	if( value > (real) WALL_BOUNDARY && value < (real)INFLOW_BOUNDARY){
// 	  for(CellIterator cell(*v); !cell.end(); ++cell){
// 	    Facet fc(mesh(), cell_map_alpha->get((*cell).index()));
// 	    Cell cc(mesh(), fc.entities(mesh().topology().dim())[0]);	
// 	    alpha_marker.set(cc.index(), 1.0);
// 	    uint cid = mesh().distdata().get_cell_global(cc.index());
// 	    alpha_block[cc.index()] = 1.0;
// 	  }
// 	}
//       }
//     }
//     else if(phase == EXPANSION_PHASE) {
//       for (VertexIterator v(boundary_mesh_alpha); !v.end(); ++v){
// 	Vertex vb(mesh(),  vertex_map_alpha->get(v->index()));
// 	gi=(mesh().distdata().get_global(vb.index(),0));
// 	alesurface.vector().get(&value, number,&gi);
// 	if((int)value == INFLOW_BOUNDARY){
// 	  for(CellIterator cell(*v); !cell.end(); ++cell){
// 	    Facet fc(mesh(), cell_map_alpha->get((*cell).index()));
// 	    Cell cc(mesh(), fc.entities(mesh().topology().dim())[0]);	  
// 	    uint cid = mesh().distdata().get_cell_global(cc.index());
// 	    alpha_block[cc.index()] = 1.0;
// 	  }
// 	}
//       }
//     }
//     else{
//       for (VertexIterator v(boundary_mesh_alpha); !v.end(); ++v){
// 	for(CellIterator cell(*v); !cell.end(); ++cell){
// 	    Facet fc(mesh(), cell_map_alpha->get((*cell).index()));
// 	    Cell cc(mesh(), fc.entities(mesh().topology().dim())[0]);	  
// 	    uint cid = mesh().distdata().get_cell_global(cc.index());
// 	    alpha_block[cc.index()] = 0.0;//check 1.0?
// 	  }
//       }
//     }
//     alpha.vector().set(alpha_block);
//     delete[] alpha_block;
//   }
//   alpha.vector().apply();


// }
//-----------------------------------------------------------------------------
void ALESolver::positionshift(Function& Fake, Function& W, std::vector<real>& space_shift){
  real* uu_block = new real[nsd*mesh().numCells()*local_dim];
  real* uu_block_shift = new real[nsd*mesh().numCells()*local_dim];
  real* w_block = new real[nsd*mesh().numCells()*local_dim];
  uint* u_indices = new uint[nsd * local_dim * mesh().numCells()];

  Fake.vector().get(uu_block,nsd*mesh().numCells()*local_dim,indices);//function until here

  W.vector().get(w_block,nsd*mesh().numCells()*local_dim,indices);
  real val[DIM];

  if(dolfin::MPI::processNumber() == fix_point_core){
    root = dolfin::MPI::processNumber();
    Vertex apex_point(mesh(),mesh().distdata().get_local(fix_point,0));
    new_obs_pos[0] = apex_point.x()[0];
    new_obs_pos[1] = apex_point.x()[1];
    new_obs_pos[2] = apex_point.x()[2];
    uint loop = 0;
    uint ch = 0;

    for (CellIterator cell(mesh()); !cell.end(); ++cell)
    {
      for (uint i = 0; i < nsd; i++) {
        for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
          if (mesh().distdata().get_global(vertex->index(),0) == fix_point){
            val[i]=w_block[loop];
            ch++;
          }
          loop++;
        }
      }
      if(ch == 3)
        break;
    }
  }

  MPI_Bcast(&val[0], DIM ,MPI_DOUBLE,root , dolfin::MPI::DOLFIN_COMM);
  MPI_Bcast(&new_obs_pos[0], DIM ,MPI_DOUBLE,root , dolfin::MPI::DOLFIN_COMM);

  for (int i = 0; i < DIM; ++i)
    obs_velo[i] = val[i];

  for(int i = 0; i < DIM; i++)
    space_shift[i] = obs_pos[i] - new_obs_pos[i];
  MeshFunction<bool> used_vertex;
  used_vertex.init(mesh(),0);
  used_vertex = false;
  uint ri = 0;
  uint w_i = 0;
  for (VertexIterator vertex(mesh()); !vertex.end(); ++vertex){
    for (uint i = 0; i < nsd; i++) 
      vertex->x()[i] += space_shift[i];
  }

  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    for (uint i = 0; i < nsd; i++) {
      for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
        uu_block_shift[w_i] = uu_block[ri] - obs_velo[i];
        u_indices[w_i++] = indices[ri++];
      } 
    }
  }
  Fake.vector().set(uu_block_shift, w_i,u_indices);
  Fake.vector().apply();
  Fake.sync_ghosts();

  delete[] uu_block;
  delete[] uu_block_shift;
  delete[] w_block;
  delete[] u_indices;

}

void ALESolver::computeInflowCenter(real inflow_center[3]) 
{
  message("ALESolver::computeInflowCenter");
  real inflow_center_local[nsd]; 

  for(uint i = 0; i < nsd; i++)
  {
    inflow_center_local[i] = 0.0;
  }
  message("ALESolver::computeInflowCenter");

  // TODO: a boundary mesh is created a lot of times. Better to do it once at each time step
  // and set the boundary_mesh member
  BoundaryMesh bmesh(mesh());
  message("ALESolver::computeInflowCenter");

  MeshFunction<dolfin::uint>* cell_map_bmesh = bmesh.data().meshFunction("cell map");

  message("ALESolver::computeInflowCenter");

  for (CellIterator facet(bmesh); !facet.end(); ++facet) 
  {
    if(sub_domains_facets_ale.get(cell_map_bmesh->get(facet->index())) == INFLOW_BOUNDARY)
    { 
      real facet_area = facet->volume();

      for(uint i = 0; i < nsd; i++) 
      {
        Point centroid = facet->midpoint();
        inflow_center_local[i] += facet_area * centroid[i];
      }
    }
  }

  message("ALESolver::computeInflowCenter");

  // Collect center of mass contribution from each PE 
  MPI_Allreduce(&inflow_center_local[0], inflow_center, nsd, MPI_DOUBLE, MPI_SUM,
      dolfin::MPI::DOLFIN_COMM);

  message("ALESolver::computeInflowCenter");

  for(uint i = 0; i < nsd; i++)
  {
    inflow_center[i] /= total_area;
  } 
}

// //-----------------------------------------------------------------------------
// void ALESolver::ComputeTimeDerivative(Mesh& mesh, Function& w, Function& w0,
//                                       real k, Function& dtw)
// {
//   dtw.vector() = w.vector();
//   dtw.vector() -= w0.vector();
//   dtw.vector() *= 1.0 / k;

//   dtw.vector().apply();
// }
//-----------------------------------------------------------------------------
void ALESolver::savecoordinates(Mesh& mesh, std::vector<Function*>& testmesh){
  real value = 0.0;
  uint number = 1;
  uint gi=0;
  for (VertexIterator vertex(mesh); !vertex.end(); ++vertex){
    Vertex vb(mesh,  vertex->index());
    gi=(mesh.distdata().get_global(vb.index(),0));
    for (int l = 0; l<DIM; l++)
      testmesh[l]->vector().set(&vb.x()[l], number,&gi);

  }
  for (int l = 0; l<DIM; l++){
    testmesh[l]->vector().apply();
    testmesh[l]->sync_ghosts();
  }
}
//-----------------------------------------------------------------------------
void ALESolver::containsoutflow(Mesh& mesh, bool& has_outflow, real centrum[], uint& normal_index, real& total_outflow){
  BoundaryMesh ib;
  ib.init_local(mesh);
  MeshFunction<dolfin::uint>* vertex_map_ib = ib.data().meshFunction("vertex map");
  real value = 0.0;
  real bvalue = 0.0;
  uint number = 1;
  uint gi=0;
  real distance = 1000.0;
  for (VertexIterator vertex(ib); !vertex.end(); ++vertex){
    Vertex vb(mesh, vertex_map_ib->get(vertex->index()));
    gi=(mesh.distdata().get_global(vb.index(),0));
    alesurface.vector().get(&value, number,&gi);
    alebool.vector().get(&bvalue, number,&gi);
    if(bvalue && (value > WALL_BOUNDARY) && (value <INFLOW_BOUNDARY)){
      if(!mesh.distdata().is_ghost(vb.index(), 0))
        total_outflow =total_outflow+1.0;
      real point_distance = 0.0;
      has_outflow = true;
      for(int i = 0; i<DIM;i++)
        point_distance += sqr(vb.x()[i]-centrum[i]);
      point_distance = sqrt(point_distance);
      if(point_distance <distance && !mesh.distdata().is_ghost(vb.index(), 0)){
        normal_index= vb.index();
        distance= point_distance;
      }
    }
  }
}

// Sets the vector of property_function to true_value for cells found in cell_marker and false_valu for other cells.
// This code was adapted from heart-valves.
void ALESolver::init_subdomain_function(MeshFunction<bool>& cell_marker, Function& property_function, real true_value, real false_value)
{
//  ComputeCellQuality();

  Cell c(mesh(), 0);
  uint local_dim = c.numEntities(0);
  UFC ufc(L->form(), mesh(), L->dofMaps());
  uint *idx  = new uint[local_dim];
  real *block = new real[local_dim];
  uint jj = 0; // Only one degree of freedom
  // Iterate through all cells in the mesh
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    ufc.update(*cell, mesh().distdata());

    // Index has to be same as index used in phi_solid.init()
    (L->dofMaps())[9].tabulate_dofs(idx, ufc.cell, cell->index());

    // If the cell is set to true in cell_marker, set block value to true_value
    if(cell_marker.get(*cell))
    {
      block[jj] = true_value;
    }
    else
    {
      block[jj] = false_value;
    }
    property_function.vector().set(block, jj+1, idx);
  }
  property_function.vector().apply();
  property_function.sync_ghosts();
  delete[] block;
}

