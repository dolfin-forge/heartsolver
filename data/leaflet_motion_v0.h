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
#include <math.h>

namespace dolfin 
{

  /************************************
  *** Geometrical mitral valve data ***
  *************************************/
  const real long_axis           = 0.0825; // Length (dm) of the half IC axis

  const real short_axis_post     = 0.1285;
  const real short_axis_ant      = 0.06424;

  const real sa_post_ratio       = 0.8; 
  const real sa_ant_ratio        = -1.625;

  const real short_axis_ratio    = short_axis_ant / short_axis_post; // Sep-
  // tolateral distances nominal ratio btw anterior and posterior minor axes
  const real long_axis_ratio     = short_axis_post / long_axis;

  const real short_axis_post_max = long_axis * long_axis_ratio;
  const real short_axis_post_min = sa_post_ratio * short_axis_post_max;

  const real short_axis_ant_max  = short_axis_ratio * short_axis_post_max;
  const real short_axis_ant_min  = sa_ant_ratio * short_axis_ant_max;

  /**************************************
  *** Timings for mitral valve events ***
  ***************************************/  

  // Diastole timings, generated from Didier Lucor's Matlab script
  const real time_Es             = 0.3906; // E-wave start = opening
  const real time_Et             = 0.5208; // E-wave peak
  const real time_Ee             = 0.6673; // E-wave end = diastasis start
  const real time_As             = 0.6673; // A-wave start = diastasis end
  const real time_At             = 0.7650; // A-wave peak 
  const real time_Ae             = 0.8301; // A-wave end = closing

/*
  const real heart_cycle_length  = time_scale * sample_times[NO_SAMPLES]; //  
  const real dia_length          = time_Ae - time_Es;
  const real sys_length          = heart_cycle_length - dia_length;   
*/

  // Time shift to make the heart cycle start in diastole  
  const real time_dia_init       = time_Es;     // Initial time of diastole (s)
  const real time_dia_final      = time_Ae;     // Final time of diastole (s) 


  /**************************************
  *** Mitral valve dynamics functions ***
  ***************************************/
  
  // Evaluate the polynomial of order n with coefficients p_i, i = 0, ..., n,
  // at (time) t
  real polyval(
      unsigned int n, 
      const real* p,
      real t)
  {
    real val = 0.0;

    for(unsigned int i = 0; i <= n; i++)
    {
      val += p[i] * pow(t, i);
    }

    return val;

  }

  // Function returning the length of the long axis (IC axis) of the mitral
  // valve
  real icAxisLength()
  {
    return long_axis;
  }

  // Function returning the length (at time t) of the short axis of the ellipse 
  // that models the leaflet.
  // ramping_polynomials[i][j] = c_ij, where the ramping function is piecewise
  // polynomial on the intervals [t_i, t_i+1]
  // p_i(t) = c_i3(t - t_i)^3 + c_i2(t - t_i)^2 + c_i1(t - t_i) + c_i0, i =
  // 0, .., 4 
  // t_0 = time_Es, t_1 = time_Et, t_2 = time_Ee, t_3 = time_As, t_4 = time_At, 
  // t_5 = time_Ae
  real leafletShortAxisLength(
      const real &t, 
      const real ramping_polynomials[5][4], 
      const real &short_axis_max)
  {

    // Initialize ramping to the value at the start of diastole 
    real ramping      = polyval(4, ramping_polynomials[0], 0.0);
  
    if(t >= time_Es and t < time_Et) 
    {
      ramping = polyval(4, ramping_polynomials[0], t - time_Es);
    }
    else if(t >= time_Et and t < time_Ee)
    {
      ramping = polyval(4, ramping_polynomials[1], t - time_Et);
    }
    else if(t >= time_Ee and t < time_As)
    {
      ramping = polyval(4, ramping_polynomials[2], t - time_Ee);
    }
    else if(t >= time_As and t < time_At)
    {
      ramping = polyval(4, ramping_polynomials[3], t - time_As);
    }
    else if(t >= time_At and t < time_Ae); 
    {
      ramping = polyval(4, ramping_polynomials[4], t - time_At);
    } 

    real short_axis   = ramping * short_axis_max;  

    printf("Short axis %.6e\n", short_axis);

    /*printf("short axis length: t %f sa_ratio %f la_ratio %f t_shift %f dum"
    "%f dum1 %f dum2 %f ramping_post %f sa_post %f\n", t, short_axis_ratio,
    long_axis_ratio, t_shift1, dum, dum1, dum2, ramping, short_axis);
*/
    return short_axis; 
  }

  real anteriorLeafletShortAxisLength(const real &t)
  {
    real rpa[5][4] = {
        {-224.779365516121, -29.9311013985239, 19.2282353995230, -0.5}, 
        {459.769184130152, -89.3547886733890, 0.0, 1.0},
        {0.0, 0.0, 0.0, 0.5},
        {-2613.67098000581, 252.711234696209, 0.0, 0.5},
        {5616.04757287071, -840.429496898965, 0, 0.85}};

    return leafletShortAxisLength(t, rpa, short_axis_ant_max);
  }

  real posteriorLeafletShortAxisLength(const real &t)
  {
    real rpv[5][4] = {
     {-67.0944988923850, -17.9145886363990, 8.07816295343342, 0.4},
     {275.861510478091, -53.6128732040334, 0.0, 1.0},
     {0.0, 0.0, 0.0, 0.7},
     {-1120.14470571677, 108.304814869803, 0.0, 0.7},
     {1778.53341184753, -275.578472795418, 0.0, 0.85}};

      return leafletShortAxisLength(t, rpv, short_axis_post_max);
  }
}

