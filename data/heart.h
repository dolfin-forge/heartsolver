//Includes all parameters which are common for all heart simulations

#ifndef H_HEART_H
#define H_HEART_H
#include <dolfin.h>
#include <dolfin/common/constants.h>

#include <dolfin/function/Function.h>
#include <dolfin/mesh/Mesh.h>

#include <dolfin/mesh/Cell.h>
#include <dolfin/mesh/Vertex.h>

#include <ufc.h>
#include <dolfin/fem/UFC.h>
#include <dolfin/fem/Form.h>

namespace dolfin
{

/*************************************
*** Domain and boundary conditions *** //TODO
*************************************/
const int DIM = 3;
const int NO_SUBDOMAINS = 4; // subdomians of the mesh incl. boundaries and interiour
enum { INNER = 0, WALL_BOUNDARY = 1, OUTFLOW_BOUNDARY = 2, INFLOW_BOUNDARY = 3};
const dolfin::uint  WALL_OUTFLOW_BOUNDARY=4;
const int SUB_DOMAIN_PRIORITIES[NO_SUBDOMAINS+1] = {INFLOW_BOUNDARY,WALL_BOUNDARY, WALL_OUTFLOW_BOUNDARY, OUTFLOW_BOUNDARY, INNER};

/***********************
*** Blood properties *** //TODO
***********************/
const dolfin::real BLOOD_DENSITY = 1.06e+0; // in meter scale: 1060.0
const dolfin::real BLOOD_VISCOSITY = 2.7e-4; // in meter scale: 0.0027

/*************************
*** Scaling parameters *** //TODO
*************************/
const double time_entity        = 1000.0; 
//const real time_scale           = 0.001;
const double scale              = 10.0;

/********************
*** Data location *** //TODO
********************/
/* 
/cfs/klemming/home/m/marwinh/Private/old/repos/heartsolver/patient_directory/v0/
/cfs/klemming/projects/snic/heartsolver/kex/marwin_noel/marwin/heartsolver/patient_directory/v0/
*/
const std::string UMU_DATA_DIR = "/cfs/klemming/home/j/joelkro/Private/old/repos/heartsolver/patient_directory/v0_LA/";
const std::string SURFACENAME ="30fps-data"; 

/***********************
*** Heart cycle data *** //TODO
***********************/
const int NO_CYCLES = 6;
const int NO_PHASES = 4;
enum { UNCHECKED = -2, NO_CHANGE = -1, ISO_PHASE = 0, CONTRACTION_PHASE = 1, EXPANSION_PHASE = 2, FORCED_INFLOW_PHASE = 3 };

/**************************
*** Heart cycle timings *** //TODO
**************************/
const int NO_SAMPLES = 25;
const double sample_times[NO_SAMPLES+1] = {0 ,66.4 ,99.6 ,132.8 ,166 ,199.2 ,232.4 ,265.6 ,298.8 ,332 ,365.2 ,398.4 ,431.6 ,464.8 ,498 ,531.2 ,564.4 ,597.6 ,630.9 ,664.1 ,697.3 ,730.5 ,763.7 ,796.9 ,830.1, 863.3};
const unsigned int index_systole_start    = 0; // should be 1, but since the MV
// matlab script can not handle a split diastole, temporary set to 0
const unsigned int index_systole_end      = 12;
const unsigned int index_diastole_start   = 12;
const double shift_start = 0; // Fine-tuning of when the cycles should start and end

// TODO: temporary initialize here with iso_sys_dia[1] = leaflet_motion.h::time_Es
// could initialize time_Es etc in this file instead
// const double iso_sys_dia[2] = {0.0, 390.6};
// const double iso_sys_dia[2] = {sample_times[index_systole_start], sample_times[index_diastole_start]};
// const double iso_sys_dia[2] = {sample_times[index_systole_start]+shift_start, sample_times[index_systole_start]+390.609+shift_start};
const double iso_sys_dia[2] = {0.0, 399.0}; // diastole start directly from Matlab script

} // namespace dolfin
#endif
