// FEniCS-HPC HeartSolver main file.
// .....................
// .....................

// Author: Frida Svelander, svel@kth.se

// Modified by:   

// First added:   2019-02-07
// Last changed:  2019-02-07

#include "Heart_Solver.h"

//using namespace dolfin;
//using namespace unicorn;
using namespace std;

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





void Heart_Solver::preparestep()
{
  ALESolver::preparestep();
  
  check_BC(t);	  
  
  MPI_Barrier(dolfin::MPI::DOLFIN_COMM); 
  
  //ALESolver::computeAlpha(sub_domains_nodes_solver);
}

int Heart_Solver::check_BC(real t) 
{
  real        time_phase  = (t * 1000.0-iso_sys_dia[0]) / sample_times[NO_SAMPLES];
  time_phase              = time_phase + 1e-7;
  int         l           = floor(time_phase);
  double      L           = floor(time_phase); //(double) l; 

  ms_since_cycle_start = t*1000.0-iso_sys_dia[0]-L*sample_times[NO_SAMPLES]+1e-7; //TODO: fmod
  message("ms_since_cycle_start check_BC: %g, lower bound %f", 
      ms_since_cycle_start, iso_sys_dia[0]);


  sys_dia_start = (0 <= ms_since_cycle_start && ms_since_cycle_start<iso_sys_dia[1]-iso_sys_dia[0]);//changing to Expansion starts
  sys_dia_end = (ms_since_cycle_start>iso_sys_dia[1]-iso_sys_dia[0]);//changing to Expansion ends

  if (phase == EXPANSION_PHASE && sys_dia_start ) {
      message("Changing BC from Expansion to Contraction (dia-sys) t %f, ms_since %f, limit %f, L %f, iso_sys_dia %f", t, ms_since_cycle_start, L*sample_times[NO_SAMPLES]+iso_sys_dia[1], L, iso_sys_dia[1]);
      phase = CONTRACTION_PHASE;
  }

  // Switch from systole to diastole
  if (phase == CONTRACTION_PHASE && sys_dia_end)
  {
    message("Changing BC from Contraction to Expansion (sys-dia) t %f, ms_since %f, limit %f, L %f, iso_sys_dia %f", t, ms_since_cycle_start, L*sample_times[NO_SAMPLES]+iso_sys_dia[1], L, iso_sys_dia[1]);
    phase = EXPANSION_PHASE;

    // Turn on solids to use for FSI. If only wanting solids in the last heartbeat, change the time to 4.5
   // if(t >= 0.8) // (t >= 4.5)
   // {
      // Set phase function for solid, viscosity and density to differ between solid and fluid
      init_subdomain_function(solid_cells, phi_solid, 0.0, 1.0); // Turn on solid MV leaflets. Also need to make sure solid_vertices are used for deformation
      init_subdomain_function(solid_cells, mu, mu_s, mu_f);
      init_subdomain_function(solid_cells, rho, rho_s, rho_f);
      
      // Add solids to masked_vertices to make sure it's not affected by mesh smoothing
      real boundary = 0.0;
      real solid = 0.0;
      uint number = 1;
      uint gi=0;
      for (VertexIterator vertex(mesh()); !vertex.end(); ++vertex)
      {
        gi=(mesh().distdata().get_global(vertex->index(),0));
        alebool.vector().get(&boundary, number, &gi);
//        phi_solid.vector().get(&solid, number, &gi);
        solidvertices.vector().get(&solid, number, &gi);
//        papillaryvertices.vector().get(&solid, number, &gi);
        if(boundary > 0.0 || solid > 0.0)
        {
          masked_vertices.set(vertex->index(), true);
        }
      }
   // }
  }

  // Update InflowProfile with current time and phase
  real time_scale   = 0.001; // Sample times are given in milliseconds
  real cycle_length = time_scale * sample_times[NO_SAMPLES];
  real sys_start    = time_scale * iso_sys_dia[0];
  real sys_end      = time_scale * iso_sys_dia[1];
  real sys_length   = sys_end - sys_start;
  real dia_length   = cycle_length - sys_length;

  real t_cycle      = time_scale * ms_since_cycle_start; // Time unit [s]
  mitral_valve.updateTime(t_cycle);

  // TODO: add to parameter file
  bool mv_model = true;
  if(mv_model)
    mitral_valve.updateOpeningArea(); 
  else 
    mitral_valve.setOpeningArea(total_area);

  message("total area: %.6f", total_area);
  message("phase: %d time: %g", phase, t);

  // Update the position (IC axis center) of the mitral valve 
  //if(phase == EXPANSION_PHASE)
  //{
  updateICAxisCenter();
  //}

  // test inflow center computation
  real inflow_center[3];
  computeInflowCenter(inflow_center);
  
  real ic_axis_center[3];
  mitral_valve.getICAxisCenter(ic_axis_center);
  message("%.6e %.6e %.6e", ic_axis_center[0], ic_axis_center[1],
  ic_axis_center[2]);
  
  if(dolfin::MPI::processNumber() == 0)
  {
    FILE *fp;
    fp = fopen("ic_axis_center.txt", "ab");

    fprintf(fp, "%.6e %.6e %.6e %.6e %.6e %.6e %.6e\n", t,
      inflow_center[0], inflow_center[1], inflow_center[2],
      ic_axis_center[0], ic_axis_center[1], ic_axis_center[2]);

    fclose(fp);
  }

  // Set boundary conditions
  _bc_mom.clear();
  _bc_con.clear();

  for (int k =0; k<bc_mom_heart[phase].size(); k++){
    message("size of bc_mom_heart %d", bc_mom_heart[phase].size());
    _bc_mom.push_back(bc_mom_heart[phase][k]);
  }

  for (int k =0; k<bc_con_heart[phase].size(); k++)
  {
    if(phase == EXPANSION_PHASE)
    {
      // Moving pressure condition attempt
      static_cast<DirichletBC*>(bc_con_heart[phase][k])->update();
    }
    _bc_con.push_back(bc_con_heart[phase][k]);
  }

  return phase;
}

 
void Heart_Solver::save(Function& U, real t)
{
  ALESolver::save(U, t);
  
  // Calculate volume
  // TODO: move somewhere else
  double total_volume = 0;
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
    total_volume += cell->volume();
}

void Heart_Solver::updateICAxisCenter() 
{
  message("HeartSolver::updateICAxisCenter");
  // Calculate center of mass of the inflow triangles
  real inflow_center[nsd];
  computeInflowCenter(inflow_center); 

  message("HeartSolver::updateICAxisCenter: inflow_center");
  // Calculate center of IC axis from the center of the inflow triangles and the
  // length of the short axes of the mitral valve
  mitral_valve.updateICAxisCenter(inflow_center);
}


  }
}
