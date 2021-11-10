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
// Last changed: 2021-11-10
//
// Changed by: Adam Skarbo Jonsson and Hanna Kylhammar
//
//
//
#include <dolfin.h>
#include "heart.h"
#include <math.h>

namespace dolfin 
{

  /************************************
  *** Geometrical mitral valve data ***
  *************************************/

  const real scale_axes		 = 0.87;  // Scaling factor to simulate mitral stenosis
  // by scaling the axes, 1 uses original healthy mitral valve. Area [1, 1.5, 2,
  // 2.5, 3, 5.23] cm^2 motsvarar scale_axes = [0.4373, 0.5356, 0.6184, 0.6914, ..., 1]
  
  const real long_axis           = scale_axes * 0.1473; // Length (dm) of the half IC axis

  const real short_axis_post_max     = scale_axes * 0.133;       //0.1285;
  const real short_axis_ant_max      = scale_axes * 0.093;            //0.06424;

 
  /**************************************
  *** Timings for mitral valve events ***
  ***************************************/  

  // Diastole timings, generated from Didier Lucor's Matlab script
  const real time_Es             = 0.3990; // E-wave start = opening
  const real time_Et             = 0.5240; // E-wave peak
  const real time_Ee             = 0.6388; // E-wave end = diastasis start
  const real time_As             = 0.7052; // A-wave start = diastasis end
  const real time_At             = 0.7640; // A-wave peak 
  const real time_Ae             = 0.8633; // A-wave end = closing


  // Time shift to make the heart cycle start in diastole  
  const real time_dia_init       = time_Es;     // Initial time of diastole (s)
  const real time_dia_final      = time_Ae;     // Final time of diastole (s) 


  /**************************************
  *** Mitral valve dynamics functions ***
  ***************************************/
  
  // Evaluate the polynomial of order n with coefficients p_i, i = 0, ..., n,
  // at (time) t
  double polyval(
      unsigned int n, 
      const double* p,
      double t)
  {
    double val = p[n];

    for(unsigned int i = 1; i <= n; i++)
    {
      val += p[n - i] * pow(t, i);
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
      const double ramping_polynomials[5][4], 
      const real &short_axis_max)
  {

    // Initialize ramping to the value at the start of diastole 
    int n             = 3;
    real ramping      = polyval(n, ramping_polynomials[0], 0.0);
  
    if(t < time_Et and t >= time_Es) 
    {
      ramping = polyval(n, ramping_polynomials[0], t - time_Es);
    }
    else if(t < time_Ee and t >= time_Et)
    {
      ramping = polyval(n, ramping_polynomials[1], t - time_Et);
    }
    else if(t < time_As and t >= time_Ee)
    {
      ramping = polyval(n, ramping_polynomials[2], t - time_Ee);
    }
    else if(t < time_At and t >= time_As)
    {
      ramping = polyval(n, ramping_polynomials[3], t - time_As);
    }
    else if(t < time_Ae and t >= time_At) 
    {
      ramping = polyval(n, ramping_polynomials[4], t - time_At);
    } 

    real short_axis   = ramping * short_axis_max;  
    
    return short_axis; 
  }

 real anteriorLeafletShortAxisLength(const real &t)
  {
    double rpa[5][4] = {
        {-2.400238102331291e+02,    -4.060480012988978e+01,     2.140231613715037e+01,    -5.720430107526884e-01},
        { 6.609587188238460e+02,    -1.138170913814663e+02,                         0,     1.000000000000000e+00},
        {                     0,                         0,                         0,     5.000000000000000e-01},
        {-3.443230223738309e+03,     3.036929057337198e+02,                         0,     5.000000000000000e-01},
        { 1.609963776766738e+02,    -1.602032024517924e+02,                         0,     8.499999999999996e-01}};

    return leafletShortAxisLength(t, rpa, short_axis_ant_max);
  }

  real posteriorLeafletShortAxisLength(const real &t)
  {
    double rpp[5][4] = {
        {-5.988589097186104e+01,    -2.342852725703474e+01,     8.664282953564673e+00,     3.999999999999999e-01},
        { 3.965752312943077e+02,    -6.829025482887980e+01,                         0,     1.000000000000000e+00},
        {                     0,                         0,                         0,     7.000000000000000e-01},
        {-1.475670095887850e+03,     1.301541024573087e+02,                         0,     7.000000000000000e-01},
        { 8.434513841222437e+00,    -4.647422450923229e+01,                         0,     8.500000000000001e-01}};

    return leafletShortAxisLength(t, rpp, short_axis_post_max);
  }
}

