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
static const int DIM = 3;
static const int NO_SUBDOMAINS = 4; // subdomians of the mesh incl. boundaries and interiour
enum { INNER = 0, WALL_BOUNDARY = 1, OUTFLOW_BOUNDARY = 2, INFLOW_BOUNDARY = 3};
static const dolfin::uint  WALL_OUTFLOW_BOUNDARY=4;
static const int SUB_DOMAIN_PRIORITIES[NO_SUBDOMAINS+1] = {INFLOW_BOUNDARY,WALL_BOUNDARY, WALL_OUTFLOW_BOUNDARY, OUTFLOW_BOUNDARY, INNER};

/***********************
*** Blood properties *** //TODO
***********************/
static const dolfin::real BLOOD_DENSITY = 1.06e+0; // in meter scale: 1060.0
static const dolfin::real BLOOD_VISCOSITY = 2.7e-4; // in meter scale: 0.0027

/*************************
*** Scaling parameters *** //TODO
*************************/
static const double time_entity = 1000.0; 
static const double scale = 10.0;

/********************
*** Data location *** //TODO
********************/
static std::string UMU_DATA_DIR = "/cfs/klemming/nobackup/s/svel/frida/software/fenics-hpc/heartsolver/frida/uq/pat02/30fps/data/";
static const std::string SURFACENAME ="30fps-data"; 

/***********************
*** Heart cycle data *** //TODO
***********************/
static const int NO_CYCLES = 6;
static const int NO_PHASES = 4;
enum { UNCHECKED = -2, NO_CHANGE = -1, ISO_PHASE = 0, CONTRACTION_PHASE = 1, EXPANSION_PHASE = 2, FORCED_INFLOW_PHASE = 3 };

/**************************
*** Heart cycle timings *** //TODO
**************************/
static const int NO_SAMPLES = 25;
static const double sample_times[NO_SAMPLES+1] = {0 ,33.2 ,66.4 ,99.6 ,132.8 ,166 ,199.2 ,232.4 ,265.6 ,298.8 ,332 ,365.2 ,398.4 ,431.6 ,464.8 ,498 ,531.2 ,564.4 ,597.6 ,630.9 ,664.1 ,697.3 ,730.5 ,763.7 ,796.9 ,830.1};
static const unsigned int index_systole_start   = 1;
static const unsigned int index_diastole_start  = 12;
static const double iso_sys_dia[2]              = {sample_times[index_systole_start], sample_times[index_diastole_start]};

/************************************
*** Geometrical mitral valve data ***
*************************************/
static const real long_axis     = 0.0825; // Length (dm) of the half IC axis

static real short_axis_post     = 0.1285;
static real short_axis_ant      = 0.06424;

static real short_axis_ratio    = short_axis_ant / short_axis_post; // Sep-
// tolateral distances nominal ratio btw anterior and posterior minor axes
static real long_axis_ratio     = short_axis_post / long_axis;

static real sa_post_ratio       = 0.8; 
static real sa_ant_ratio        = -1.625;

static real short_axis_post_max = long_axis * long_axis_ratio;
static real short_axis_post_min = sa_post_ratio * short_axis_post_max;

static real short_axis_ant_max  = short_axis_ratio * short_axis_post_max;
static real short_axis_ant_min  = sa_ant_ratio * short_axis_ant_max;

/**************************************
*** Timings for mitral valve events ***
***************************************/  

static real time_scale          = 0.001;
static real cycle_length        = time_scale * sample_times[NO_SAMPLES]; //  
static real sys_length          = time_scale * (sample_times[12] - sample_times[1]);   
static real dia_length          = cycle_length - sys_length;

// Time shift to make the cycle start in diastole  
static real time_init           = 0.0;         // Initial time of diastole (s)
static real time_final          = dia_length;  // Final time of diastole (s) 

// Diastole timings, generated from Didier Lucor's Matlab script
static real time_Es             = 0.3906; // E-wave start = opening
static real time_Et             = 0.5208; // E-wave peak
static real time_Ee             = 0.6673; // E-wave end = diastasis start
static real time_As             = 0.6673; // A-wave start = diastasis end
static real time_At             = 0.7650; // A-wave peak 
static real time_Ae             = 0.8301; // A-wave end = closing

static real time_init_lucor     = 0.32;
static real time_final_lucor    = 1.0;
static real dia_length_lucor    = time_final_lucor - time_init_lucor;

static real t_shift1            = 0.15 * (dia_length / dia_length_lucor); 
static real t_shift2            = t_shift1;

static real t1                  = time_init + t_shift1; 
static real t2                  = time_final - t_shift2;

} // namespace dolfin
#endif
