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

// three dimensions
static const int DIM = 3;
// max number of heart cycles
static const int NO_CYCLES = 6;

// subdomains
static const int NO_SUBDOMAINS = 4; // subdomians of the mesh incl. boundaries and interiour
enum { INNER = 0, WALL_BOUNDARY = 1, OUTFLOW_BOUNDARY = 2, INFLOW_BOUNDARY = 3};
static const dolfin::uint  WALL_OUTFLOW_BOUNDARY=4;
static const int NO_PHASES = 4;
enum { UNCHECKED = -2, NO_CHANGE = -1, ISO_PHASE = 0, CONTRACTION_PHASE = 1, EXPANSION_PHASE = 2, FORCED_INFLOW_PHASE = 3 };

static const int SUB_DOMAIN_PRIORITIES[NO_SUBDOMAINS+1] = {INFLOW_BOUNDARY,WALL_BOUNDARY, WALL_OUTFLOW_BOUNDARY, OUTFLOW_BOUNDARY, INNER};
static const dolfin::real BLOOD_DENSITY = 1.06e+0; // in meter scale: 1060.0
static const dolfin::real BLOOD_VISCOSITY = 2.7e-4; // in meter scale: 0.0027
static const double time_entity = 1000.0;

static const double PRESSURE[3]={94, 101, 0.0};//not necessary any more
static const double iso_dia_sys[2]={1020, 1113};//arbitrarily set at the moment since only two phases
static const double scale = 10.0; 

static std::string UMU_DATA_DIR = "/cfs/klemming/nobackup/s/svel/frida/software/fenics-hpc/heartsolver/frida/uq/pat02/pat02_30fps/pat02_30fps-endo/";
static const int NO_SAMPLES = 25;
static const double sample_times[NO_SAMPLES+1] = {0 ,33.2 ,66.4 ,99.6 ,132.8 ,166 ,199.2 ,232.4 ,265.6 ,298.8 ,332 ,365.2 ,398.4 ,431.6 ,464.8 ,498 ,531.2 ,564.4 ,597.6 ,630.9 ,664.1 ,697.3 ,730.5 ,763.7 ,796.9 ,830.1};
// systole start: 2diastole start: 13
static const double iso_sys_dia[2]= {33.2, 398.4};
static const std::string SURFACENAME ="pat02_30fps-endo";
#endif
