// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.

// Modified by 
// Matthias Aechtner 2008
// Jeannette Spühler 2011-02-10
// Last changed: 2017-06-25


#include <dolfin.h>
#include "ALESolver.h"
#include "heart.h"
#include "InflowProfile.h"

#ifndef __HEART_SOLVER_
#define __HEART_SOLVER_

namespace dolfin {
  namespace unicorn {

    void getMinimumCellSize(Mesh& mesh, real& hmin)
    {
      // Get minimum cell diameter                                                                                    
      hmin = 1.0e6;
      for (CellIterator cell(mesh); !cell.end(); ++cell)
      {
        if ((*cell).diameter() < hmin) hmin = (*cell).diameter();
      }
    }


    class Heart_Solver : public ALESolver
    {
      public:
        Heart_Solver(Function& U, Function& U0, Mesh& mesh,
            Array<BoundaryCondition*> *bc_mom ,
            Array<BoundaryCondition*> *bc_con,
            Function& f, real viscosity, real density, real time_step_size, real T,
            Mesh_Deformer& mesh_deformer,
            MBC_Function& bcf_mom_wall, 
            MBC_Function& bcf_mom_in,
            BoundaryMesh& boundary_mesh, 
            MeshFunction<dolfin::uint>& sub_domains_nodes,
            dolfin::uint& fix_point, 
            dolfin::uint& fix_point_core,
            Function& boolbc, 
            Function& testsurface, 
            real centrum[],
            Checkpoint& chkp,
            real& mag_velocity, 
            MeshFunction<dolfin::uint>& sub_domains_facets, 
            dolfin::uint& mitral_point, 
            dolfin::uint& mitral_point_core, 
            real& phi, 
            real& theta,
            real* inflow_center,
            InflowProfile &inflow_profile, 
            MitralValve &mitral_valve) : 
              ALESolver(mesh,
                  U, 
                  U0,
                  _bc_mom, 
                  _bc_con,
                  f, 
                  viscosity, 
                  density, 
                  T, 
                  time_step_size, 
                  mesh_deformer, 
                  bcf_mom_wall, 
                  bcf_mom_in, 
                  boundary_mesh, 
                  fix_point,
                  fix_point_core, 
                  boolbc, 
                  testsurface,
                  centrum,
                  chkp,
                  mag_velocity,
                  sub_domains_facets, 
                  mitral_point,
                  mitral_point_core, 
                  phi, 
                  theta,
                  inflow_center,
                  inflow_profile),
                  inflow_profile(inflow_profile),
                  mitral_valve(mitral_valve),
                  volume_out("volume.m"),
                  sub_domains_nodes_solver(sub_domains_nodes),
                  bc_mom_heart(bc_mom), 
                  bc_con_heart(bc_con)
      {
      }

        ~Heart_Solver() 
        {
        }

      private:

        void preparestep()
        {
          ALESolver::preparestep();
          check_BC(t);	  
          MPI_Barrier(dolfin::MPI::DOLFIN_COMM); 
          //	  ALESolver::computeAlpha(sub_domains_nodes_solver);
        }

        int check_BC(real t) 
        {
          real        time_phase  = (t * 1000.0) / sample_times[NO_SAMPLES];
          time_phase              = time_phase + 1e-7;
          int         l           = floor(time_phase);
          double      L           = floor(time_phase); //(double) l; 

          ms_since_cycle_start = t*1000.0-L*sample_times[NO_SAMPLES]+1e-7;
          message("ms_since_cycle_start check_BC: %g, lower bound %f", 
              ms_since_cycle_start, iso_sys_dia[0]);


          sys_dia_start = (iso_sys_dia[0] <= ms_since_cycle_start && ms_since_cycle_start<iso_sys_dia[1]);//changing to Expansion starts
          sys_dia_end = (t*1000.0>=L*sample_times[NO_SAMPLES]+iso_sys_dia[1]);//changing to Expansion ends

          if (phase == EXPANSION_PHASE && sys_dia_start ) {
            message("Changing BC from Expansion to Contraction (dia-sys) t %f, ms_since %f, limit %f, L %f, iso_sys_dia %f", t, ms_since_cycle_start, L*sample_times[NO_SAMPLES]+iso_sys_dia[1], L, iso_sys_dia[1]);
            phase = CONTRACTION_PHASE;
          }

          if (phase == CONTRACTION_PHASE && sys_dia_end) {
            message("Changing BC from Contraction to Expansion (sys-dia) t %f, ms_since %f, limit %f, L %f, iso_sys_dia %f", t, ms_since_cycle_start, L*sample_times[NO_SAMPLES]+iso_sys_dia[1], L, iso_sys_dia[1]);
            phase= EXPANSION_PHASE;
          } 


          _bc_mom.clear();
          _bc_con.clear();

          for (int k =0; k<bc_mom_heart[phase].size(); k++){
            message("size of bc_mom_heart %d", bc_mom_heart[phase].size());		  
            _bc_mom.push_back(bc_mom_heart[phase][k]);
          }

          // Update InflowProfile with current time and phase
          // Assumes that t_cycle = 0 at the start of diastole
          // TODO: currently assumes that the measured cycle starts in diastole
          real time_scale = 0.001;
          real cycle_length = time_scale * sample_times[NO_SAMPLES];
          real sys_start    = time_scale * iso_sys_dia[0];
          real sys_end      = time_scale * iso_sys_dia[1];
          real sys_length   = sys_end - sys_start;
          real dia_length   = cycle_length - sys_length;
          real t_simulation = time_scale * ms_since_cycle_start;
          real t_cycle      = fmod(dia_length - sys_start + t_simulation,
              cycle_length);
          mitral_valve.updateTime(t_cycle);
          //printf("\n dia_length %f sys_start %f cycle_length %f t_cycle %f\n",
          //dia_length, sys_start, cycle_length, t_cycle);

          //bc() = bc_mom_heart[phase]; //bc() function with TimeDependentSolver to assign correct BC to TimeDependentSolver

          for (int k =0; k<bc_con_heart[phase].size(); k++)
            _bc_con.push_back(bc_con_heart[phase][k]);

          message("phase: %d time: %g", phase, t);
          return phase;
        }


        void save(Function& U, real t)
        {
          ALESolver::save(U, t);
          // calculate volume
          double total_volume = 0;
          for (CellIterator cell(mesh()); !cell.end(); ++cell)
            total_volume += cell->volume();
        }

        Function bcf_mom;
        InflowProfile& inflow_profile;  // For update of a time dependent 
        // inflow profile (Frida)
        // TODO: reference? Problem with copy
        // constructor
        MitralValve& mitral_valve;      // For representation of the time
        // dependent open part of the mitral 
        // valve (Frida)
        // TODO: reference?

        std::ofstream volume_out;
        std::vector<double> volumes;

        Array<BoundaryCondition*> _bc_mom, _bc_con;
        Array<BoundaryCondition*>* bc_con_heart;
        Array<BoundaryCondition*>* bc_mom_heart;
        double ms_since_cycle_start;
        bool sys_dia_start;
        bool sys_dia_end;
        bool dia_sys_start;
        bool dia_sys_end;
        MeshFunction<dolfin::uint> sub_domains_nodes_solver;

    };
  }
}
#endif
