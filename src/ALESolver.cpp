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
//#include <dolfin/fem/Form.h>
//#include "heart.h"
#include "ALESolver.h"
//#include "FormFactory.h"

using namespace dolfin;
using namespace dolfin::unicorn;
using namespace std;
ALESolver::ALESolver(Mesh& mesh, Function& velocity,Function& initial_velocity,
    std::vector<BoundaryCondition*>& bc_mom,
    std::vector<BoundaryCondition*>& bc_con,
    Function& f,
    real viscosity, real density, //TODO: not in AV
    real T, real time_step_size,
    Mesh_Deformer&  mesh_deformer, //TODO: not in AV
    MBC_Function& bcf_mom_wall, 
    MBC_Function& bcf_mom_in, 
    BoundaryMesh& boundary_mesh,
    std::size_t& fix_point, 
    std::size_t& fix_point_core,
    Function& boolbc,
    Function& testsurface,
    real centrum[],
    Checkpoint& chkp,
    real& mass_flow_rate,
    MeshValues<std::size_t, Facet, 1>& sub_domains_facets, 
    std::size_t& mitral_point, 
    std::size_t& mitral_point_core, 
    real& phi, 
    real& theta, 
    InflowProfile &inflow_profile) :
      TimeDependentPDE(mesh, bc_mom, T, "real"), 
      //Um(mesh),
      U(velocity),
      U0(initial_velocity),
      nu(viscosity), 
      rho(density),
      bc_mom(bc_mom), 
      bc_con(bc_con),
      phase(CONTRACTION_PHASE),
      mesh_deformer(mesh_deformer),sample(0),cell_marker(mesh), indices(0),
      c_indices(0), node_normal(mesh), cell_b_marker(mesh),
      fix_point(fix_point),  h0(mesh), qual(mesh), smoothed_cells(mesh),
      smoother(0), lsmoother(0), masked_vertices(mesh), pfile("velo.bin"),
      afile("stabi.bin"), chkp(chkp), alpha_marker(mesh),
      fix_point_core(fix_point_core), mass_flow_rate(&mass_flow_rate), sub_domains_facets_ale(sub_domains_facets), old_volume(0), mitral_point(mitral_point), mitral_point_core(mitral_point_core), check_restart(false), cfl(0.1), tolerance(1.0e-02), total_Entry(0.0), phi(&phi), theta(&theta){  

        rho = density;
        real beta = dolfin_get<real>("beta");
        //which phase
        if(beta>0.0)
          phase = CONTRACTION_PHASE; 
        else
          phase = EXPANSION_PHASE;

        if(dolfin::MPI::rank() == 0)
          dolfin_set("output destination", "terminal");
        else
          dolfin_set("output destination", "silent");
        
        cfl=dolfin_get<real>("adapt_tol");
        k = cfl*time_step_size;

        message("k %f, timestep: %f, final T %f, cfl %f", k, time_step_size, T, cfl);  
        no_samples = NO_CYCLES*sample_times[NO_SAMPLES];
        message("sample %f, %d, %d, %f, %d", T, no_samples, NO_CYCLES,
            sample_times[NO_SAMPLES],NO_SAMPLES); // frida - %d - no_samples 

        if(chkp.time() != 0.0){ 
          this->t = chkp.time()+k;
          message("set time %f", this->t);
          check_restart = true;
        }


        numberofcores = dolfin::MPI::size();
        area = 0;

        savecounter = 1;
        while((time_step_size*savecounter)<1e-3)
          savecounter=10.0*savecounter;

        message("savecounter: %d", savecounter);
        setParameters();

//        nuf = new Function(mesh, nu);
//        kf = new Function(mesh, k);
//        Function* lmbdaf = new Function(mesh, 0.0 * 2.0 / 3.0 );
        nuf = nu;
	kf = k;
	lmbda = 1.0;
	mu = 1.0;
	phif = phi; // In FormFactory this was 1.0, why didn't they use the argument?
	sigma = 1.0;

//        FormFactory(mesh,
//            a, L, aC, LC,
//            U, U0,Um, W, Wm, P, *nuf, d1, d2, d3,rho,*kf,f,volume, MeanP, normal_ale, alpha);

        coeff_a["Um"] = &Um;
        coeff_a["Wm"] = &Wm;
        coeff_a["nu"] = &nuf;
        coeff_a["D1"] = &d1;
        coeff_a["D2"] = &d2;
        coeff_a["phi"] = &phif;
        coeff_a["mu"] = &mu;
        coeff_a["lmbda"] = &lmbda;
        coeff_a["k"] = &kf;
	coeff_a["n"] = &nuf; // This is from FormFactory, but it seems very wrong! What's n?
        coeff_a["alpha"] = &alpha;

        coeff_L["U"] = &U;
        coeff_L["U0"] = &U0;
        coeff_L["Um"] = &Um;
        coeff_L["W"] = &W;
        coeff_L["Wm"] = &Wm;
        coeff_L["P"] = &P;
        coeff_L["nu"] = &nuf;
        coeff_L["D1"] = &d1;
        coeff_L["D2"] = &d2;
        coeff_L["phi"] = &phif;
        coeff_L["F"] = &f;
        coeff_L["mu"] = &mu;
        coeff_L["lmbda"] = &lmbda;
        coeff_L["k"] = &kf;
        //coeff_L["normal"] = &normal; TODO: undeclared identifier
        coeff_L["alpha"] = &alpha;

        coeff_aC["D1"] = &d1;

        coeff_LC["U"] = &U;
        coeff_LC["U0"] = &U0;
        coeff_LC["D1"] = &d1;
        coeff_LC["Um"] = &Um;
        coeff_LC["Wm"] = &Wm;

        coeff_meanP["P"] = &P;

        a = BilinearForm::create<NavierStokes3D>(mesh, coeff_a);
        L = LinearForm::create<NavierStokes3D>(mesh, coeff_L);
        aC = BilinearForm::create<NavierStokesPressure3D>(mesh, coeff_aC);
        LC = LinearForm::create<NavierStokesPressure3D>(mesh, coeff_LC);
        MeanP = Functional::create<MeanPressure>(mesh, coeff_meanP);

        init(*a, *L, 0,0,0);
        init(U, U0);

/*        Um.init(mesh, Umx, *L, 3);
        W.init(mesh, Wx, *L, 0);
        W0.init(mesh, W0x, *L, 0);
        X0.init(mesh, X0x, *L, 0);
        Xtmp.init(mesh, Xtmpx, *L, 0);
        Xtmp2.init(mesh, Xtmp2x, *L, 0);
        X.init(mesh, Xx, *L, 0);
        Wm.init(mesh, Wmx, *L, 3);
        P.init(mesh, Px, *aC, 0);
        d1.init(mesh, d1x, *L, 8);
        d2.init(mesh, d2x, *L, 9);
        d3.init(mesh, d3x, *L, 9);
        U_eval.init(mesh,Uevalx,*L,0);
        U_eval_mean.init(mesh,Uevalmeanx,*L,3);
        volume.init(mesh, volumex,*L,9);
        alpha.init(mesh, Alphax,*L,9);
        Fake.init(mesh, ALEx,*L,0);
        dtu.init(mesh, dtux, *L, 0);
        Ela.init(mesh, Elax, *L, 0);*/
	P.init(aC->trial_space());


        for (int l = 0; l<DIM; l++){
          testmesh.push_back(new Function); 
          testvec.push_back(new Vector);
          //testmesh[l]->init(mesh, *testvec[l], *aC, 0); TODO:
          testmesh[l]->vector().zero();
          testmesh[l]->sync();
        }

        //alesurface.init(mesh, surfacevec, *aC, 0);
        //alebool.init(mesh, boolvec, *aC, 0);


        // initialize special BC for moving boundaries
        bcf_mom_in.init(W, *L);
        bcf_mom_wall.init(W, *L);
        inflow_profile.init(W, *L); 
        //normal_ale.init(mesh, normalx, *L, 15);
        normal_ale.sync();

        func.insert({"U", &U});
        func.insert({"U0", &U0});
        func.insert({"Um", &Um});
        func.insert({"W", &W});
        func.insert({"W0", &W0});
        func.insert({"Xtmp", &Xtmp});
        func.insert({"X0", &X0});
        func.insert({"Wm", &Wm});
        func.insert({"P", &P});
        func.insert({"d1", &d1});
        func.insert({"d2", &d2});
        func.insert({"U_eval", &U_eval});
        func.insert({"U_eval_mean", &U_eval_mean});
        func.insert({"volume", &volume});
        func.insert({"alpha", &alpha});
        func.insert({"Fake", &Fake});
        func.insert({"dtu", &dtu});
        func.insert({"d3", &d3});
        func.insert({"normal_ale", &normal_ale});
        func.insert({"alesurface", &alesurface});
        func.insert({"alebool", &alebool});

        meshmap.insert({"mesh", &mesh});

        std::ifstream myfile("func_file.txt"); //TODO: should it be empty??


        if(!chkp.time()!=0.0){
          alesurface.vector() = testsurface.vector();
          alesurface.sync();

          alebool.vector() = boolbc.vector();
          alebool.sync();
        }

        //init(*a, *L, 0,0,0);
        definedofs(*L);
        if(!indices) {
          error("indices not initialized for constructor");
        }

        if(chkp.time()!=0.0){
          message("before adding %.50f", (chkp.time()+k)*1000.0*((real)savecounter));
          real step = (chkp.time()+k)*1000.0+1e-5;
          message("before ceil %.50f", step);
          real step_2 = (chkp.time()+k)*1000.0+1e-5;
          message("before ceil %.50f", step_2);
          sample = floor(step);
          sample = sample+1;
          int solution_sample = floor(step); //floor(step_2)+1;
          chkp.load("func_file.txt", func);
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
        /*std::pair<Function*, std::string> u_output(&Fake, "Velocity");//velocity relative to apex is saved
        std::pair<Function*, std::string> p_output(&P, "Pressure");
        output.push_back(u_output);
        output.push_back(p_output);*/

        real *ale_block = new real[nsd * local_dim * mesh.num_cells()];
        size_t *ale_indices = new size_t[nsd * local_dim * mesh.num_cells()];
        MeshValues<bool,Vertex,1> ale_vertex(mesh,0);
        //ale_vertex.init(mesh,0);
        ale_vertex = false;
        std::size_t ri = 0;
        std::size_t w_i = 0;
        std::size_t gi_ale = 0;
        real value_ale =0.0;
        std::size_t number_ale = 0;
        outflowindex = 0;
        bool outbool = true;

        for (CellIterator cell(mesh); !cell.end(); ++cell)
        {
          for (std::size_t i = 0; i < nsd; i++) {
            for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
              if (!ale_vertex[*vertex] && !mesh.distdata()[DIM].is_ghost(vertex->index())) {
                ale_block[w_i]=node_normal.basis()[i].vector()[vertex->index()];
                ale_indices[w_i++] = indices[ri];
                gi_ale=(mesh.distdata()[0].get_global(vertex->index()));
                alesurface.vector().get(&value_ale, number_ale,&gi_ale);
                if ( i == 2)
                  ale_vertex(*vertex) = true;	    
              }
              ri++;
            }	  
          }
        }

        normal_ale.vector().set(ale_block,w_i, ale_indices);
        normal_ale.vector().apply();
        normal_ale.sync();
        Presidual.init(P.vector().local_size());
        //cell_marker.init(mesh.topology().dim());

        has_outflow = false;
        normal_index = 0;
        total_outflow = 0.0;
        total_outflow_parallel = 0.0;
        Mean_parallel = 0;

        //needed to calculate number of points which are included in outflow area
        ALESolver::containsoutflow(mesh, has_outflow, centrum, normal_index, total_outflow);

        if(!chkp.time()!=0.0)
          MPI_Allreduce(&total_outflow,&total_outflow_parallel, 1, MPI_DOUBLE,MPI_SUM, dolfin::MPI::DOLFIN_COMM); 


        for (int i=0;i<DIM;i++){
          obs_velo.push_back(0.0);
          obs_pos.push_back(0.0);
          space_shift.push_back(0.0);
          new_obs_pos.push_back(0.0);
          n_core_inflow.push_back(0.0);
        }

        MPI_Status root_status;
        if(dolfin::MPI::rank() == fix_point_core){
          Vertex apex_point(mesh, mesh.distdata()[0].get_local(fix_point));

          root = dolfin::MPI::rank();
          new_obs_pos[0] = apex_point.x()[0];
          new_obs_pos[1] = apex_point.x()[1];
          new_obs_pos[2] = apex_point.x()[2];
          if(!chkp.time()!=0.0){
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

          for (int i = 0; i < dolfin::MPI::size(); i++)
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
        mqual->compute();

        //h0.init(mesh.topology().dim());
        //alpha_marker.init(mesh.topology().dim());

        //smoothed_cells.init(mesh.topology().dim());
        //masked_vertices.init(0);
        for (CellIterator c(mesh); !c.end(); ++c)
        {
          Cell& cell = *c;
          smoothed_cells(cell.index()) = true;
        }
        for (CellIterator c(mesh); !c.end(); ++c)
        {
          Cell& cell = *c;
          h0(cell) = cell.diameter();
          alpha_marker(cell) = 0.0;
        }

        if(!chkp.time()!=0.0)
          shift();

        //check
        BoundaryMesh ib(mesh, BoundaryMesh::Type::exterior);
        
        MeshValues<std::size_t, Vertex, 1> vertex_map_ib(ib,0); // ib.data().meshFunction("vertex map");
        real value = 0.0;
        std::size_t number = 1;
        std::size_t gi=0;
        for (VertexIterator vertex(ib); !vertex.end(); ++vertex){
          Vertex vb(mesh,  vertex_map_ib(vertex->index()));
          gi=(mesh.distdata()[0].get_global(vb.index()));
          alebool.vector().get(&value, number,&gi);
          if(value > 0.0){
            {
              masked_vertices(vb.index()) = true;
            }
          }
        }

        if(!chkp.time()!=0.0){
          for(int i = 0; i < 0; i++) 
          {
            qual.compute();
            smoothMesh(false);
            qual.compute();
          }
        }
        qual.compute();

        mu_bar = qual.mu_min;

        if(dolfin::MPI::rank() == 0){

          std::string mean_pressure_file="mean_pressure_volume.m";
          mean_pressure_volume_File.open(mean_pressure_file.c_str(),ios_base::app);
          //std::string force_fname = "force_file.m";
          //    forceFile.open(force_fname.c_str(), ios_base::app);
          //std::string energy_fname = "energy_file.m";
          //    energyFile.open(energy_fname.c_str(), ios_base::app);
          std::string work_fname = "work_file.m";
          workFile.open(work_fname.c_str(), ios_base::app);

          if(!chkp.time()!=0.0){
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
        double ms_since_cycle_start = 0;
        std::string Variable_fname = "variables.txt";
        if(!chkp.time()!=0.0 && dolfin::MPI::rank() == 0){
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
//  FormIncinerationPlant(_a, _Lf, aC, LC, MeanP);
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
void ALESolver::computeW(bool solid)
{
  W.vector() = X.vector(); 
  W.vector().apply();
  W.sync();
  W.vector() -= X0.vector();
  W.vector().apply();
  W.sync();
  W.vector() /=k;
  W.vector().apply();
  W.sync();
}
//-----------------------------------------------------------------------------
void ALESolver::save(Function& U, real t)
{  
  if(dolfin::MPI::rank() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

  message("Saving ALESolver");
  message("sample save outside %d",sample);  

  message("cfl %f at time %f", cfl, t); 
  if ( (sample == 0) || (t +1.0e-5) >= (T)*(real(sample)/real(no_samples))){
    Fake.vector() = U.vector();
    Fake.sync();
    //create mesh filename
    positionshift(Fake,W, space_shift); // so that apex is fix point
    real value = 0.0;
    real bvalue = 0.0;
    std::size_t number = 1;
    std::size_t gi=0;
    std::stringstream mesh_number;
    message("sample save %d at time %f",sample, t);  
    mesh_number << std::setfill('0') << std::setw(6) << sample;  
    std::stringstream mesh_filename;
    mesh_filename << "mesh_file" << mesh_number.str() << ".bin" << std::ends;
    File mesh_file(mesh_filename.str());
    //solutionfile<<output; //TODO: it looks like the operator leads to an error... maybe never entering the if?
    mesh_file << mesh();


    //calculate mean Work/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ComputeVolInv(mesh(), volume);//Check: volume function not necessary
    //volume_pressure=0.0;
    //volume_pressure=assembler->assemble(*MeanP);
    Assembler::assemble(volume_pressure, *MeanP, true);

    Cell c(mesh(), 0);
    UFCCell ufc_cell(c);
    std::size_t *idx  = new std::size_t[nsd * local_dim];
    real *XX_block = new real[nsd * local_dim];  
    real mean = 0;
    real Mean = 0;
    real Max = 0;
    real max = 0;
    Mean_parallel = 0;
    Max_parallel = 0;
    MeshValues<bool,Vertex,1> used_vertex(mesh(),0);
    //used_vertex.init(mesh(),0);
    used_vertex = true;

    // Update the mesh
    for (CellIterator cell(mesh()); !cell.end(); ++cell)
    {
      ufc_cell.update(*cell);
      (a->dofmaps())[3]->tabulate_dofs(idx, ufc_cell, *cell);

      Fake.vector().get(XX_block, nsd * local_dim, idx);

      std::size_t j = 0;
      for(VertexIterator v(*cell); !v.end(); ++v)
      {
        Vertex& vertex = *v;
        bool check_used = used_vertex(vertex);
        gi=(mesh().distdata()[0].get_global(vertex.index()));
        alesurface.vector().get(&value, number,&gi);
        mean = 0.0;
        if(value > WALL_BOUNDARY && value < INFLOW_BOUNDARY && check_used){
          {
            used_vertex(vertex) = false;
            for(std::size_t i = 0; i < nsd; i++)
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

    if(dolfin::MPI::rank() == 0)
    {
      mean_pressure_volume_File << t << "\t" << volume_pressure / total_volume_ale << "\t" << total_volume_ale <<
        "\t" << *mass_flow_rate << "\t" << total_area << "\t"<<total_volume_ale << "\t"<<Mean_parallel << "\t" << Max_parallel << "\n";
      mean_pressure_volume_File.flush();
    }

    for (std::size_t i = 0; i < nsd; i++) 
      for (VertexIterator vertex(mesh()); !vertex.end(); ++vertex)
        vertex->x()[i] -= space_shift[i];
    chkp.write("primal", this->t-k, meshmap, func, vectormap);    


    sample+=1;
  }

  if(sample%101 ==0){
    std::stringstream name_chkp; 
    name_chkp <<"Save"<<sample<<"_"; 
    chkp.write(name_chkp.str(), this->t-k, meshmap, func, vectormap);
  }

  if(dolfin::MPI::rank() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

}
//-----------------------------------------------------------------------------
void ALESolver::computeP()
{
  MPI::startTimer();
  Assembler::assemble(Pb, *LC, reset_tensor);
  //  KrylovSolver solver(bicgstab, jacobi);
  KrylovSolver solver(bicgstab, default_pc);
  //KrylovSolver solver(gmres, bjacobi);
  //KrylovSolver solver(bicgstab, ilu);
  Assembler::assemble(PM, *aC, reset_tensor);
  message("bc mom %d bc con %d", bc_mom.size(), bc_con.size());
  for (std::size_t i = 0; i < bc_con.size(); i++)
    bc_con[i]->apply(PM, Pb, *aC);
  solver.solve(PM, Px, Pb);
  PM.mult(Px,Presidual);
  Presidual -= Pb;
  P.sync();
  message("ComputeP took %f time",MPI::stopTimer());

}
//-----------------------------------------------------------------------------
void ALESolver::shift()
{
  U0.vector()=U.vector();
  U0.sync();
  W0.vector()=W.vector();
  W0.sync();
}
//-----------------------------------------------------------------------------
void ALESolver::computeX(Function& XX)
{
  // Copy mesh coordinates into X std::vector/function
  int d = mesh().topology().dim();
  Cell c(mesh(), 0);
  UFCCell ufc_cell(c);
  std::size_t local_dim = c.num_entities(0);
  std::size_t *idx  = new std::size_t[d * local_dim];
  std::size_t *id = new std::size_t[d * local_dim];
  real *XX_block = new real[d * local_dim];  
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    ufc_cell.update(*cell);
    (a->dofmaps())[3]->tabulate_dofs(idx, ufc_cell, *cell);

    std::size_t ii = 0;
    std::size_t jj = 0;    
    for(std::size_t i = 0; i < d; i++) 
    {
      for(VertexIterator v(*cell); !v.end(); ++v, ii++) 
      {
        if (!mesh().distdata()[DIM].is_ghost(v->index())) 
        {
          XX_block[jj] = v->x()[i];
          id[jj++] = idx[ii];
        }
      }
    }
    XX.vector().set(XX_block, jj, id);//TODO: what is this setting??

  }
  XX.vector().apply();

  XX.sync();

  delete[] XX_block;
  delete[] idx;
  delete[] id;
}

void computeXinc() //TODO: added now! k is not defined
{
  Xinc.vector() = U.vector();
  Xinc.vector().apply(); 
  Xinc.sync(); 

  Xinc.vector() += W0.vector();
  Xinc.vector().apply(); 
  Xinc.sync(); 

  
  Xinc.vector() *= 0.5*k;
  Xinc.vector().apply(); 
  Xinc.sync(); 

  Xinc.vector() += X0.vector();
  Xinc.vector().apply(); 
  Xinc.sync();  

}

void NSESolver::computeS() //TODO: added now! Sresidual is not defined

  Sresidual = S.vector();

  //ComputeVolInv(vol_invx);
  //Stmp.zero();
  Assembler::assemble(Sdot.vector(), L(), reset_tensor);

  S.vector() = Sdot.vector();
  S.vector().apply(); 
  S.sync(); 

  S.vector() += Sdot0.vector();
  S.vector().apply(); 
  S.sync(); 

  S.vector() *= 0.5*k;
  S.vector().apply(); 
  S.sync(); 

  S.vector() += S0.vector();
  S.vector().apply(); 
  S.sync(); 

  
  // FIXME: Zero out stress in fluid cells, why is this necessary? //TODO: update to dolfin9
  if(true)
  {
    int d = mesh().topology().dim();
    int N = mesh().numVertices();
    if(MPI::numProcesses() > 1)
      N = mesh().distdata().global_numVertices();
    int M = mesh().numCells();
    if(MPI::numProcesses() > 1)
      M = mesh().distdata().global_numCells();
    
    UFC ufc(aS->form(), mesh(), aS->dofMaps());
    Cell c(mesh(), 0);
    uint local_dim = c.numEntities(0);
    uint *idx  = new uint[d * d * local_dim];
    uint *id  = new uint[d * d * local_dim];
    real *S_block = new real[d * d * local_dim];  
    
    for (CellIterator cell(mesh()); !cell.end(); ++cell)
    {
        ufc.update(*cell, mesh().distdata());
        (aS->dofMaps())[0].tabulate_dofs(idx, ufc.cell, cell->index());

        uint jj = 0;    
        for(int ii = 0; ii < d * d; ii++)
        {
          S_block[jj] = 0.0;
          id[jj++] = idx[ii];
        }
        if(!solid_cells.get(*cell))
          S.vector().set(S_block, jj, id);
    }
    
    S.vector().apply();
    delete[] S_block;
    delete[] idx;
    delete[] id;
    
  }
  
  Sresidual -= S.vector();

  real relincr = 0.0;
  if(S.vector().norm(l2) > 1.0e-8)
    relincr = Sresidual.norm(l2) / S.vector().norm(l2);

  incr += relincr;
}
//-----------------------------------------------------------------------------
void ALESolver::deform(Function& XX)
{

  MeshGeometry& geometry = mesh().geometry();
  size_t d = mesh().topology().dim();
  size_t N = mesh().num_vertices();
  if(MPI::size() > 1)
    N = mesh().num_global_vertices();

  MeshValues<bool, Vertex, 1> boundary_vertices(mesh(), 0);
  boundary_vertices = false;
  BoundaryMesh ib(mesh(), BoundaryMesh::Type::exterior);
  MeshValues<std::size_t,Vertex,1> vertex_map_ib(ib, 0);
  real value = 0.0;
  std::size_t number = 1;
  std::size_t gi=0;
  for (VertexIterator vertex(ib); !vertex.end(); ++vertex){
    Vertex vb(mesh(),  vertex_map_ib(vertex->index()));
    gi=(mesh().distdata()[0].get_global(vb.index()));
    alebool.vector().get(&value, number,&gi);
    if(value > 0.0){
      {
        boundary_vertices(vb.index()) = true;
      }
    }
  }

  Cell c(mesh(), 0);
  UFCCell ufc_cell;
  std::size_t local_dim = c.num_entities(0);
  std::size_t *idx  = new std::size_t[d * local_dim];
  real *XX_block = new real[d * local_dim];  

  // Update the mesh
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    ufc_cell.update(*cell);
    (a->dofmaps())[3]->tabulate_dofs(idx, ufc_cell, *cell);

    XX.vector().get(XX_block, d * local_dim, idx);

    std::size_t j = 0;
    for(VertexIterator v(*cell); !v.end(); ++v)
    {
      Vertex& vertex = *v;

      if(!boundary_vertices(vertex))
      {
        for(std::size_t i = 0; i < d; i++)
        {
          geometry.x(i)[vertex.index()] = XX_block[i * local_dim + j];
        }
      }
      j++;
    }
  }

  delete[] XX_block;
  delete[] idx;

  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);
}
//-----------------------------------------------------------------------------
void ALESolver::smoothMesh(bool adaptive)
{
  computeX(Xtmp2);
  qual.compute();
  real q_before = qual.mu_min;
  MeshValues<bool, Cell, 1> smoothed(mesh(), mesh().topology().dim());

  smoothed = true;

  //ElasticSmoother smoother(mesh());
  if(!smoother)
    smoother = new ElasticSmoother(mesh());
  if(!lsmoother)
    lsmoother = new LaplacianSmoother(mesh());

  message("mu_bar :%f, %f, %f", mu_bar, 0.7*mu_bar,0.4*mu_bar);
  message("Mesh quality before laplace: %g, time %f", qual.mu_min, t);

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
    Xtmp.sync();
    Xtmp.vector() *= k;
    Xtmp.vector() += Xtmp2.vector();
    Xtmp.vector().apply();
    Xtmp.sync();
    deform(Xtmp);
    did_smoothing = true;
  }

  qual.compute();
  message("Mesh quality after laplace: %g, time %f", qual.mu_min, t);
  Ela.vector().zero();

  if(true )
  {

    dolfin_set("ODE discrete tolerance", 1e-5);
    dolfin_set("ODE maximum iterations", 50);

    if(qual.mu_min < 0.5 * mu_bar)
    {
      dolfin_set("Smoother max time steps", 10);
      message("worst quality");
      smoother->smooth(smoothed, masked_vertices, h0, Ela, smoothed_cells);
      did_smoothing = true;
    }
    else if(qual.mu_min < 0.75 * mu_bar)
    {
      dolfin_set("Smoother max time steps", 5);
      message("improve quality");
      smoother->smooth(smoothed, masked_vertices, h0, Ela, smoothed_cells);
      did_smoothing = true;
    }
    else
    {
      dolfin_set("Smoother max time steps", 2);
      message("keep quality");
      smoother->smooth(smoothed, masked_vertices, h0, Ela, smoothed_cells);
      did_smoothing = true;
    }

    if(!smoother->reset_tensor)
      smoother->J->zero();

    smooth_counter = 0;
  }

  smooth_counter++;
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
  /*  std::vector<MeshFunction<real>*> old_coords;

      for(std::size_t i = 0; i < _mesh->topology().dim(); i++){
      old_coords.push_back(new MeshFunction<real>(mesh(),0));
      for (VertexIterator vertex(mesh()); !vertex.end(); ++vertex)
      old_coords[i]->set(vertex->index(),vertex->x()[i]);
      }*/

  computeX(X0);
  qual.compute();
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
  qual.compute();

  message("Mesh quality after: %f", qual.mu_min);
  message("--------------------------------------------------");
  qual.disp();
  computeX(X);
  computeW(true); //TODO: can we get rid of the argument??
  message("W0 norm: %f" ,W.vector().norm(linf)); // TODO: why w0?

  //calculate normal to outflow or inflow area
  // this part can be improved by iterating over inner_boundary instead of whole mesh
  real *ale_block = new real[nsd * local_dim * mesh().num_cells()];
  size_t *ale_indices = new size_t[nsd * local_dim * mesh().num_cells()];
  MeshValues<bool, Vertex, 1> ale_vertex(mesh(), 0);
  //ale_vertex.init(mesh(),0);
  ale_vertex = false;
  std::size_t ri = 0;
  std::size_t w_i = 0;

  real value =0.0;
  std::size_t number = 1;
  std::size_t gi=0;
  std::size_t inflow_counter = 0; 

  for (std::size_t i = 0; i < nsd; i++) 
    n_core_inflow[i] = 0.0;

  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    for (std::size_t i = 0; i < nsd; i++) {
      for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
        if (!ale_vertex(*vertex) && !mesh().distdata()[DIM].is_ghost(vertex->index())) {//necessary to check if ghost? apply would overwrite it
          ale_block[w_i]=node_normal.basis()[i].vector()[vertex->index()];
          ale_indices[w_i++] = indices[ri];
          gi=(mesh().distdata()[0].get_global(vertex->index()));
          alesurface.vector().get(&value, number,&gi);
          if(value > OUTFLOW_BOUNDARY){

            for (std::size_t i = 0; i < nsd; i++)
              n_core_inflow[i] += node_normal.basis()[i].vector()[vertex->index()];
            inflow_counter +=1; 
          }
          if ( i == 2)
            ale_vertex(*vertex) = true;	    
        }
        ri++;
      }
    }
  }
  normal_ale.vector().set(ale_block,w_i, ale_indices);
  normal_ale.vector().apply();
  normal_ale.sync();

  real entry= 0.0; 
  total_Entry = 0.0; 
  for (std::size_t i = 0; i < nsd; i++) {
    entry = n_core_inflow[i]; 
    MPI_Allreduce(&entry, &total_Entry, 1, MPI_DOUBLE, MPI_SUM, dolfin::MPI::DOLFIN_COMM);
    n_core_inflow[i] = total_Entry; 
  }

  total_counter = 0; 
  MPI_Allreduce(&inflow_counter, &total_counter, 1, MPI_INT, MPI_SUM, dolfin::MPI::DOLFIN_COMM);

  for (std::size_t i = 0; i < nsd; i++) 
    n_core_inflow[i] = n_core_inflow[i]/total_counter;

  //change direction, fix me, should check direction of n but maybe not necessary since normal outwards
  for (std::size_t i = 0; i < nsd; i++) 
    n_core_inflow[i] = n_core_inflow[i]-2*n_core_inflow[i]; 

  real n_core_norm = 0.0;
  for (std::size_t i = 0; i < nsd; i++) 

    n_core_norm +=sqr(n_core_inflow[i]);
  n_core_norm =  sqrt(n_core_norm);
  *theta = acos(n_core_inflow[1]/n_core_norm);//y coordinate is height
  *phi = acos(n_core_inflow[0]/sqrt(sqr(n_core_inflow[0]) +sqr(n_core_inflow[2]))); 

  message("node x %f, y %f, z %f, theta %f, phi %f",  n_core_inflow[0],n_core_inflow[1],n_core_inflow[2],(180/M_PI)*(*theta), (180/M_PI)*acos(n_core_inflow[0]/sqrt(sqr(n_core_inflow[0]) +sqr(n_core_inflow[2]))));



  MPI_Status root_status;
  if(has_outflow){
    Cell c(mesh(),0);
    UFCCell ufc_cell(c);
    value =0.0;
    real bvalue =0.0;
    number = 1;
    gi=0;
    std::size_t *all_indices = new std::size_t[DIM*local_dim];
    std::size_t* vec_indices = new std::size_t[DIM];
    real* n_core = new real[DIM];
    for (std::size_t i = 0; i < nsd; i++) 
      n_core[i] = node_normal.basis()[i].vector()[normal_index];

    for (CellIterator cell(mesh()); !cell.end(); ++cell)
    {  
      local_dim = cell->num_entities(0);
      ufc_cell.update(*cell);            
      (L->dofmaps())[3]->tabulate_dofs(all_indices, ufc_cell, *cell); 
      int j = 0;
      for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
        gi=(mesh().distdata()[0].get_global(vertex->index()));
        alesurface.vector().get(&value, number,&gi);
        for (std::size_t i = 0; i < nsd; i++)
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
  normal_ale.sync();
  area = 0.0;
  total_volume_ale = 0.0;
  real vol_core = 0.0;
  total_area = 0.0;
  BoundaryMesh bmesh(mesh(),BoundaryMesh::Type::exterior);
  MeshValues< std::size_t, Cell, 1> cell_map_bm(bmesh, 0); //MeshFunction<std::size_t>* cell_map_bm = bmesh.data().meshFunction("cell map");
  
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
    vol_core += cell->volume();

  real inflow_center_local[nsd]; // Frida
  for(std::size_t i = 0; i < nsd; i++)
  {
    inflow_center_local[i] = 0.0;
  }

  //if(phase == EXPANSION_PHASE) //Frida
  //{ 

    if(bmesh.num_cells()) 
    {
      for (CellIterator facet(bmesh); !facet.end(); ++facet) 
      {
        if(sub_domains_facets_ale(cell_map_bm(facet->index())) == INFLOW_BOUNDARY)
        {
          real facet_area = facet->volume();
          area += facet_area;

          for(std::size_t i = 0; i < nsd; i++) // Frida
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
  
  for(std::size_t i = 0; i < nsd; i++) // Frida
  {
    *(inflow_center + i) /= total_area;
  } 
 
  if(dolfin::MPI::rank() == 0)
  {
    FILE *fp;
    fp = fopen("inflow_center_old.txt", "ab");

    fprintf(fp, "%.6e %.6e %.6e %.6e\n", t,
      inflow_center[0], inflow_center[1], inflow_center[2]);

    fclose(fp);
  }


  // Mass flow rate
  *mass_flow_rate = (fabs(old_volume - total_volume_ale)) / k; // (k * total_area); 
  
  // Update previous time step volume
  old_volume = total_volume_ale;

  //  for (std::size_t i = 0; i < _mesh->topology().dim(); ++i)
  //delete old_coords[i];
  delete[] ale_indices;
  delete[] ale_block;

  message("Leaving ALESolver::preparestep");

}
//-----------------------------------------------------------------------------
void ALESolver::prepareiteration()
{
  //TODO: add solid

  computeMean(mesh(), Um, U);
  computeMean(mesh(), Wm, W);
  computeStabilization(mesh(), U, W, nu, k,
      d1x, d2x,d3x);
  computeP();
  reassemble = true;
}
//-----------------------------------------------------------------------------
void ALESolver::u0()
{
  if(!chkp.time()!=0.0){
    U.vector().zero();
    P.vector().zero();
    W.vector().zero();
  }

  d1.vector().zero();
  d2.vector().zero();
  volume.vector().zero();
  alpha.vector().zero();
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

void ALESolver::computeStabilization(Mesh& mesh, Function& w,  Function& wmesh, real nu, real k, 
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
  /*
  or(std::size_t i =0; i < (3 * local_dim) ; i++, wp += local_dim) 
  normw += sqr( (*(wp) + *(wp + 1) + *(wp + 2) + *(wp + 3)) / local_dim);    
  normw = sqrt(normw);
   */

  real C1 = 4.0;

  real C2 = 2.0;

  real C3 = 1.0;

  real normw; 
  real *d1_block = new real[mesh.num_cells()];
  real *d2_block = new real[mesh.num_cells()];
  real *d3_block = new real[mesh.num_cells()];
  size_t *rows = new size_t[mesh.num_cells()];
  real *w_block = new real[nsd * local_dim * mesh.num_cells()];
  real *wmesh_block = new real[nsd * local_dim * mesh.num_cells()];
  w.vector().get(w_block, nsd*local_dim * mesh.num_cells(), indices);
  wmesh.vector().get(wmesh_block, nsd*local_dim * mesh.num_cells(), indices);
  real *wp = &w_block[0];
  real *wpmesh = &wmesh_block[0];
  std::size_t ci = 0;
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

    for(std::size_t i =0; i < nsd ; i++) {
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

    std::size_t cid = 0;
    if ( MPI::size() > 1) 
      cid = mesh.distdata()[3].get_global((*cell).index());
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


  d1vector.set(d1_block, mesh.num_cells(), rows);
  d2vector.set(d2_block, mesh.num_cells(), rows);
  d3vector.set(d3_block, mesh.num_cells(), rows);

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
  real *vc_block = new real[nsd * local_dim * mesh.num_cells()];
  real *vm_block = new real[nsd*mesh.num_cells()];
  v.vector().get(vc_block, nsd * local_dim * mesh.num_cells(), indices);

  std::size_t mi = 0;
  real cellmean = 0.0;  
  std::size_t ri = 0;
  for (CellIterator c(mesh); !c.end(); ++c)
  {
    for (std::size_t i = 0; i < nsd; i++) {
      cellmean = 0.0;
      for (VertexIterator n(*c); !n.end(); ++n)
        cellmean += vc_block[ri++];
      cellmean /= c->num_entities(0);
      vm_block[mi++] = cellmean;

    } 
  }
  vmean.vector().set(vm_block,nsd * mesh.num_cells(), c_indices);
  vmean.sync();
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

//-----------------------------------------------------------------------------
void ALESolver::ComputeVolInv(Mesh& mesh, Function& volume)
{
  double vol_per_core = 0.0;
  total_volume_ale = 0.0;
  for (CellIterator cell(mesh); !cell.end(); ++cell)
    vol_per_core += cell->volume();
  MPI_Allreduce(&vol_per_core, &total_volume_ale, 1, MPI_DOUBLE, MPI_SUM, dolfin::MPI::DOLFIN_COMM);
  real* vm_block= new real[mesh.num_cells()];
  size_t mi=0;
  size_t* rows= new size_t[mesh.num_cells()];
  for (CellIterator cell(mesh); !cell.end(); ++cell){
    vm_block[mi] =1.0/vol_per_core;
    rows[mi++]=mesh.distdata()[3].get_global((*cell).index());
  }

  volume.vector().set(vm_block,mesh.num_cells(), rows);
  volume.vector().apply();

  delete[] rows;
  delete[] vm_block;
}
//-----------------------------------------------------------------------------
void ALESolver::definedofs(Form& form){

  nsd = mesh().topology().dim(); 

  Cell c(mesh(), 0);
  UFCCell ufc_cell(c);
  local_dim = c.num_entities(0);
  if(!indices) {
    indices = new size_t[nsd * local_dim * mesh().num_cells()];

    std::size_t *ip = &indices[0];    
    for (CellIterator cell(mesh()); !cell.end(); ++cell)
    {      
      ufc_cell.update(*cell);            
      (form.dofmaps())[3]->tabulate_dofs(ip, ufc_cell, *cell);            
      ip += nsd * local_dim;      
    }
  }

  if(!c_indices) {
    c_indices = new size_t[nsd * mesh().num_cells()];
    size_t *cip = &c_indices[0];
    for(CellIterator c(mesh()); !c.end(); ++c) {
      ufc_cell.update(*c);
      (form.dofmaps())[3]->tabulate_dofs(cip, ufc_cell, *c);
      cip += nsd;
    }
  }
}

//-----------------------------------------------------------------------------
void ALESolver::positionshift(Function& Fake, Function& W, std::vector<real>& space_shift){
  real* uu_block = new real[nsd*mesh().num_cells()*local_dim];
  real* uu_block_shift = new real[nsd*mesh().num_cells()*local_dim];
  real* w_block = new real[nsd*mesh().num_cells()*local_dim];
  size_t* u_indices = new size_t[nsd * local_dim * mesh().num_cells()];

  Fake.vector().get(uu_block,nsd*mesh().num_cells()*local_dim,indices);//function until here

  W.vector().get(w_block,nsd*mesh().num_cells()*local_dim,indices);
  real val[DIM];

  if(dolfin::MPI::rank() == fix_point_core){
    root = dolfin::MPI::rank();
    Vertex apex_point(mesh(),mesh().distdata()[0].get_local(fix_point));
    new_obs_pos[0] = apex_point.x()[0];
    new_obs_pos[1] = apex_point.x()[1];
    new_obs_pos[2] = apex_point.x()[2];
    std::size_t loop = 0;
    std::size_t ch = 0;

    for (CellIterator cell(mesh()); !cell.end(); ++cell)
    {
      for (std::size_t i = 0; i < nsd; i++) {
        for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
          if (mesh().distdata()[0].get_global(vertex->index()) == fix_point){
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
  MeshValues<bool, Vertex, 1> used_vertex(mesh(),0);
  used_vertex = false;
  std::size_t ri = 0;
  std::size_t w_i = 0;
  for (VertexIterator vertex(mesh()); !vertex.end(); ++vertex){
    for (std::size_t i = 0; i < nsd; i++) 
      vertex->x()[i] += space_shift[i];
  }

  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    for (std::size_t i = 0; i < nsd; i++) {
      for (VertexIterator vertex(*cell); !vertex.end(); ++vertex){
        uu_block_shift[w_i] = uu_block[ri] - obs_velo[i];
        u_indices[w_i++] = indices[ri++];
      } 
    }
  }
  Fake.vector().set(uu_block_shift, w_i,u_indices);
  Fake.vector().apply();
  Fake.sync();

  delete[] uu_block;
  delete[] uu_block_shift;
  delete[] w_block;
  delete[] u_indices;

}

void ALESolver::computeInflowCenter(real inflow_center[3]) 
{
  message("ALESolver::computeInflowCenter");
  real inflow_center_local[nsd]; 
  
  for(std::size_t i = 0; i < nsd; i++)
  {
    inflow_center_local[i] = 0.0;
  }
 message("ALESolver::computeInflowCenter");

  // TODO: a boundary mesh is created a lot of times. Better to do it once at each time step
  // and set the boundary_mesh member
  BoundaryMesh bmesh(mesh(), BoundaryMesh::Type::exterior);
  message("ALESolver::computeInflowCenter");
 
  MeshValues<std::size_t, Cell, 1> cell_map_bmesh(bmesh, 0);

  message("ALESolver::computeInflowCenter");

  for (CellIterator facet(bmesh); !facet.end(); ++facet) 
    {
      if(sub_domains_facets_ale(cell_map_bmesh(facet->index())) == INFLOW_BOUNDARY)
    { 
        real facet_area = facet->volume();
  
        for(std::size_t i = 0; i < nsd; i++) 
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

  for(std::size_t i = 0; i < nsd; i++)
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
  std::size_t number = 1;
  std::size_t gi=0;
  for (VertexIterator vertex(mesh); !vertex.end(); ++vertex){
    Vertex vb(mesh,  vertex->index());
    gi=(mesh.distdata()[0].get_global(vb.index()));
    for (int l = 0; l<DIM; l++)
      testmesh[l]->vector().set(&vb.x()[l], number,&gi);

  }
  for (int l = 0; l<DIM; l++){
    testmesh[l]->vector().apply();
    testmesh[l]->sync();
  }
}
//-----------------------------------------------------------------------------
void ALESolver::containsoutflow(Mesh& mesh, bool& has_outflow, real centrum[], size_t& normal_index, real& total_outflow){
  BoundaryMesh ib(mesh, BoundaryMesh::Type::exterior);
  MeshValues<std::size_t, Vertex, 1> vertex_map_ib(ib,0); // = ib.data().meshFunction("vertex map");
  real value = 0.0;
  real bvalue = 0.0;
  std::size_t number = 1;
  std::size_t gi=0;
  real distance = 1000.0;
  for (VertexIterator vertex(ib); !vertex.end(); ++vertex){
    Vertex vb(mesh, vertex_map_ib(vertex->index()));
    gi=(mesh.distdata()[0].get_global(vb.index()));
    alesurface.vector().get(&value, number,&gi);
    alebool.vector().get(&bvalue, number,&gi);
    if(bvalue && (value > WALL_BOUNDARY) && (value <INFLOW_BOUNDARY)){
      if(!mesh.distdata()[DIM].is_ghost(vb.index()))
        total_outflow =total_outflow+1.0;
      real point_distance = 0.0;
      has_outflow = true;
      for(int i = 0; i<DIM;i++)
        point_distance += sqr(vb.x()[i]-centrum[i]);
      point_distance = sqrt(point_distance);
      if(point_distance <distance && !mesh.distdata()[DIM].is_ghost(vb.index())){
        normal_index= vb.index();
        distance= point_distance;
      }
    }
  }
}

