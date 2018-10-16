// This file includes models for the motion of the leaflets in the mitral 
// valve of the human heart.
//
// It is assumed that the mitral annulus can be described by two ellipses,
// each representing either the anterior or the posterior leaflet.
//
// The models are used to define the inflow profile during diastole.
//
// The models were originally developed by Didier Lucor.
// 
// Author: Frida Svelander
//
// First added: 2017-12-14
// Last changed: 2017-12-14

#include <dolfin.h>

namespace dolfin 
{
  // TODO: change to patient specific values. Current values are from Didier
  // Lucor's example profile
  // TODO: read static data from file  
  // TODO is this file completely replaced by the patient specific file 
  // leaflet_motion_pat02_30fps.h?

  // Patient specific parameters
  static real long_axis           = 28.0 / 2.0; // Length (mm) of the half 
  // Inter-commissural (IC) axis //TODO The lengths should be in dm. Compare
  // leaflet_motion_pat02_30fps.h 

  static real short_axis_post     = 21.1;
  static real short_axis_ant      = 10.4;
  static real short_axis_ratio    = short_axis_ant / short_axis_post; // Sep-
  // tolateral distances nominal ratio btw anterior and posterior minor axes
  static real long_axis_ratio     = short_axis_post / long_axis;

  static real sa_post_ratio       = 0.8; 
  static real sa_ant_ratio        = -1.625;

  static real time_init           = 0.32; // Initial time of diastole (s)
  static real time_final          = 1.0;  // Final time of diastole (s) 

  static real t_shift1            = 0.15; 
  static real t_shift2            = t_shift1;

  static real short_axis_post_max = long_axis * long_axis_ratio;
  static real short_axis_post_min = sa_post_ratio * short_axis_post_max;

  static real short_axis_ant_max  = short_axis_ratio * short_axis_post_max;
  static real short_axis_ant_min  = sa_ant_ratio * short_axis_ant_max;

  static real t1                  = time_init + t_shift1; 
  static real t2                  = time_final - t_shift2;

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

