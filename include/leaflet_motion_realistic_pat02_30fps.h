// This file includes models for the motion of the leaflets in the mitral 
// valve of the human heart.
//
// It is assumed that the mitral annulus can be described by two ellipses,
// each representing either the anterior or the posterior leaflet.
//
// The models are used to define the inflow profile during diastole.
//
// The models were originally developed by Didier Lucor.
// The models are adapted to fit the geometry of the patient pat02_30fps
//
// This model corresponds to Didier Lucor's script ellipses_time2.m
//
// Author: Frida Svelander
//
// First added: 2017-12-14
// Last changed: 2017-12-14

#include <dolfin.h>
#include "heart.h"

namespace dolfin 
{
  // Patient specific parameters
  // Currenty this is an approximation made after
  // looking at the solution in end diastole in Paraview
  // The ellipses are currently assumed to be axis aligned
  // This makes the inflow area smaller, since the inflow triangles form
  // an ellipse that is not axis-aligned
  // The area of the triangles marked as inflow is already smaller in 
  // end diastole than the areas of Didier

  static real long_axis           = 0.0825; // Length (dm) of the half 
  // Inter-commissural (IC) axis

  static real short_axis_post     = 0.1285;
  static real short_axis_ant      = 0.06424;
  static real short_axis_ratio    = short_axis_ant / short_axis_post; // Sep-
  // tolateral distances nominal ratio btw anterior and posterior minor axes
  static real long_axis_ratio     = short_axis_post / long_axis;

  static real sa_post_ratio       = 0.8; 
  static real sa_ant_ratio        = -1.625;

  static real time_scale          = 0.001;
  static real cycle_length        = time_scale * sample_times[NO_SAMPLES]; //  
  static real sys_length          = time_scale * (sample_times[12] -
  sample_times[1]);   
  static real dia_length          = cycle_length - sys_length;
  static real time_init           = 0.0;         // Initial time of diastole (s)
  static real time_final          = dia_length;  // Final time of diastole (s) 

  static real time_init_lucor     = 0.32;
  static real time_final_lucor    = 1.0;
  static real dia_length_lucor    = time_final_lucor - time_init_lucor;

  static real t_shift1            = 0.15 * (dia_length / dia_length_lucor); 
  static real t_shift2            = t_shift1;

  static real short_axis_post_max = long_axis * long_axis_ratio;
  static real short_axis_post_min = sa_post_ratio * short_axis_post_max;

  static real short_axis_ant_max  = short_axis_ratio * short_axis_post_max;
  static real short_axis_ant_min  = sa_ant_ratio * short_axis_ant_max;

  static real t1                  = time_init + t_shift1; 
  static real t2                  = time_final - t_shift2;

  // printf("");
  // Function returning the length of the long axis (IC axis) of the mitral
  // valve
  real icAxisLength()
  {
    return long_axis;
  }

  // Function returning the length (at time t) of the short axis of the ellipse 
  // that models the leaflet.
  real leafletShortAxisLength(
      const real &t, 
      const real &dum, 
      const real &short_axis_max)
  {
    bool time_step1   = (t >= time_init and t < t1); 
    bool time_step2   = (t > t1 and t <= t2);
    bool time_step3   = (t > t2);

    real dum1         = dum / (t1 - time_init); 
    real dum2         = -dum / (time_final - t2);

    real ramping      = (dum1 * t + 1.0 - dum1 * t1) * time_step1 + time_step2 + 
      (dum2 * t + 1.0 - dum2 * t2) * time_step3; 

    real short_axis   = ramping * short_axis_max;  

    /*printf("short axis length: t %f sa_ratio %f la_ratio %f t_shift %f dum"
    "%f dum1 %f dum2 %f ramping_post %f sa_post %f\n", t, short_axis_ratio,
    long_axis_ratio, t_shift1, dum, dum1, dum2, ramping, short_axis);
*/
    return short_axis; 
  }

  real anteriorLeafletShortAxisLength(const real &t)
  {
    real dum = 1.0 - short_axis_ant_min / short_axis_ant_max;

    return leafletShortAxisLength(t, dum, short_axis_ant_max);
  }

  real posteriorLeafletShortAxisLength(const real &t)
  {
    real dum = 1.0 - short_axis_post_min / short_axis_post_max;

   return leafletShortAxisLength(t, dum, short_axis_post_max);
  }
}

