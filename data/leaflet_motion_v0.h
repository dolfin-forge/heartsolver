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
// and corresponds to case v0 in KTH Box (Lucor, Hoffman, Svelander)
//
// This model corresponds to Didier Lucor's scripts Get_MV_dynamics.m, 
// which depends on Get_MV_timings.m and get_mesh_and_mitral_landmarks_xx.m
//
// Author: Frida Svelander
//
// First added: 2018-12-05
// Last changed: 2018-12-05

#include <dolfin.h>
#include "heart.h"

namespace dolfin 
{
  /**************************************
  *** Mitral valve dynamics functions ***
  ***************************************/
  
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

