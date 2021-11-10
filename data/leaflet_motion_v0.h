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
// Last changed: 2020-12-04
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
  const real time_Es             = 0.4201; // currently manual because it looks good in paraview //0.3896; //0.3830; // E-wave start = opening
  const real time_Et             = 0.5252; //0.5132; // E-wave peak
  const real time_Ee             = 0.6444; //0.6265; // E-wave end = diastasis start
  const real time_As             = 0.7108; //0.6929; // A-wave start = diastasis end
  const real time_At             = 0.7793; //0.7574; // A-wave peak 
  const real time_Ae             = 0.8301; // A-wave end = closing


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
        {-1.742087441251014e+02,    -3.836875899831175e+01,     1.999927580866084e+01,    -5.720430107526884e-01},
        { 5.894341909657263e+02,    -1.054503782272289e+02,                         0,     1.000000000000000e+00},
	{                     0,                         0,                         0,     5.000000000000000e-01},
        {-2.183105877741330e+03,     2.241336885541498e+02,                         0,     5.000000000000000e-01},
        { 5.373154119191726e+03,    -8.236329209033729e+02,                         0,     8.500000000000014e-01}};
//      {-192.084376219415,  -42.694691630016,   20.889133816742,  -0.572043010753},
//      { 687.773699943132,  -116.875003122395,   0,                1.000000000000},
//      {0,                   0,                     0,                   0.500000000000},
//      {-2613.670980005793,   252.711234696208,   0,                   0.500000000000},
//      {1238.964866970709,  -362.845478106542,   0,                   0.850000000000}};
      //{-176.902444770586e+000, -42.3993780764435e+000, 20.0399935540595e+000, -500.000000000000e-003},
      //{687.773699943132e+000, -116.875003122395e+000, 0.00000000000000e+000, 1.00000000000000e+000},
      //{0.00000000000000e+000, 0.00000000000000e+000, 0.00000000000000e+000, 500.000000000000e-003},
      //{-2.61367098000579e+003, 252.711234696208e+000, 0.00000000000000e+000, 500.000000000000e-003},
      //{1.79001661618937e+003, -435.028784802044e+000, 0.00000000000000e+000, 850.000000000000e-003}};

    return leafletShortAxisLength(t, rpa, short_axis_ant_max);
  }

  real posteriorLeafletShortAxisLength(const real &t)
  {
    double rpp[5][4] = {
        {-3.998367401098076e+01,     -2.182880302783585e+01,     8.119957143640599e+00,     3.999999999999999e-01},
        { 3.536605145794358e+02,     -6.327022693633734e+01,                         0,     1.000000000000000e+00},
        {                     0,                          0,                         0,     7.000000000000000e-01},
        {-9.356168047462788e+02,      9.605729509463504e+01,                         0,     7.000000000000000e-01},
        { 1.605722007531381e+03,     -2.558280595632475e+02,                         0,     8.499999999999996e-01}};
//      {-42.921185157525,  -24.209888316809,   8.488023993803,   0.400000000000},
//      {412.664219965879,  -70.125001873437,       0,   1.000000000000},
//      {                0,                   0,                   0,   0.700000000000},
//      {-1120.144705716771,   108.304814869804,                   0,   0.700000000000},
//      {330.238351968348,  -110.362934936073,                   0,   0.850000000000}};
      //{-42.9211851575252e+000, -24.2098883168091e+000, 8.48802399380271e+000, 400.000000000000e-003},
      //{412.664219965879e+000, -70.1250018734372e+000, 0.00000000000000e+000, 1.00000000000000e+000},
      //{0.00000000000000e+000, 0.00000000000000e+000, 0.00000000000000e+000, 700.000000000000e-003},
      //{-1.12014470571677e+003, 108.304814869803e+000, 0.00000000000000e+000, 700.000000000000e-003},
      //{535.368118526369e+000, -141.018338266496e+000, 0.00000000000000e+000, 850.000000000000e-003}};

      return leafletShortAxisLength(t, rpp, short_axis_post_max);
  }
}

