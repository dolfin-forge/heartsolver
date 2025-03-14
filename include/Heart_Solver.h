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
#include "Eikonal.h"

#ifndef __HEART_SOLVER_
#define __HEART_SOLVER_

namespace dolfin {
  namespace unicorn {

    void getMinimumCellSize(Mesh &mesh, real& hmin);

    class Heart_Solver : public ALESolver
    {
      public:
        Heart_Solver(Function& U, Function& U0, Mesh& mesh,
            Array<BoundaryCondition*> *bc_mom ,
            Array<BoundaryCondition*> *bc_con,
            Function& f,
            real viscosity,
            real shear_modulus,
            real density_f,
            real density_s,
            real K_inv,
            real time_step_size,
            real T,
            Mesh_Deformer& mesh_deformer,
            MBC_Function& bcf_mom_wall, 
            MBC_Function& bcf_mom_in,
            BoundaryMesh& boundary_mesh, 
            MeshFunction<dolfin::uint>& sub_domains_nodes,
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
            InflowProfile &inflow_profile,
            MitralValve &mitral_valve) : 
              ALESolver(mesh,
                  U, 
                  U0,
                  _bc_mom, 
                  _bc_con,
                  f, 
                  viscosity,
                  shear_modulus,
                  density_f,
                  density_s,
                  K_inv,
                  T, 
                  time_step_size, 
                  mesh_deformer, 
                  bcf_mom_wall, 
                  bcf_mom_in, 
                  boundary_mesh, 
                  fix_point,
                  fix_point_core, 
                  boolbc,
                  solid_cells,
                  solid_vertices,
                  solidvertices,
                  porous_cells,
                  porousvertices,
		  papillary_cells,
                  papillary_vertices,
		  papillaryvertices,
                  testsurface,
                  centrum,
                  chkp,
                  mass_flow_rate,
                  sub_domains_facets, 
                  mitral_point,
                  mitral_point_core, 
                  phi, 
                  theta,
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
        // Prepare for a new time step
        void preparestep(); 
        
        // Update the time dependent boundary conditions of the equations
        // governing the blood flow in the heart 
        int check_BC(real t);
       
        // Save the state of the HeartSolver before the next time step 
        void save(Function& U, real t);

        // Move the center of the IC axis of the mitral valve as the heart
        // geometry moves 
        void updateICAxisCenter(); 
       
        // Member variables
        Function bcf_mom;
        InflowProfile& inflow_profile;  // For update of time dependent 
        // inflow profile TODO: reference? Problem with copy constructor
        MitralValve& mitral_valve;      // For representation of the time
        // dependent open part of the mitral valve 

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

        Function UEikonal;
        Vector UEikonal_x;
        Form* EikonalL; 
        
        void computeDistance(real& check_distance);


    };
  }
}
#endif
