// Author: Frida Svelander
//
// Modified by: Samuel Eriksson Lidbrink & Ludvig Lindström
//
// First added: 2017-12-10
// Last changed: 2021-03-08

#include "Leaflet.h"

using namespace dolfin;
using namespace dolfin::unicorn;

Leaflet::Leaflet(
    const real ic_axis_center[3],
    const real* ic_axis_length,
    real (*calcShortAxisLength)(const real &t),
    const real &short_axis_max,
    const real *cos_alpha,
    const real *sin_alpha,
    const real clip_pos,
    const real clip_width,
    const real scale):
    ic_axis_length(ic_axis_length),
    short_axis_max(short_axis_max),
    cos_alpha(cos_alpha), 
    sin_alpha(sin_alpha),
    clip_pos(clip_pos),
    clip_width(clip_width),
    scale(scale),
    left_width(*ic_axis_length * (1+clip_pos)-clip_width/2),
    right_width(*ic_axis_length * (1-clip_pos)-clip_width/2),
    scaleL(scale),
    scaleR(scale*right_width/left_width),
    short_min(calcShortAxisLength(0))
{
  this->calcShortAxisLength = calcShortAxisLength;

  for(int i = 0; i < 3; i++)
  {
    this->ic_axis_center[i] = ic_axis_center[i];
  }

}


bool Leaflet::encapsulates(const real *x, const real &t) const
{
    // pointIsInsideOpening has been updated so it manages to check all points
    return pointIsInsideOpening(x, t);
}

bool Leaflet::forecloses(const real *x, const real &t) const
{
  return !pointIsInsideOpening(x, t);

}

bool Leaflet::isInversed(const real &t) const
{
  // The leaflet is in an inverse position if the short axis length is negative

  real short_axis_length = calcShortAxisLength(t);
  return short_axis_length < 0.0; 
}

real Leaflet::openingArea(const real &t) const
{
  // Currently assumes that the geometrical shape defining the leaflet is
  // described by a half ellipse
  real short_axis_length = calcShortAxisLength(t);
  

  return 0.25 * DOLFIN_PI * (short_axis_length - short_min) * (right_width * scaleR + left_width * scaleL);  
}

bool Leaflet::pointIsInsideOpening(const real *x, const real &t) const 
{
  // Assume that the leaflet curvature and the IC axis enclose a half-ellipse
  // with ic_axis_center in the ic_axis_center of the IC axis
  // Assume it is known that x is on the same side of the IC axis as the 
  // half-ellipse

  uint x_local = 2; // z-axis is local x-axis, to make the coordinate system
  uint y_local = 0; // right handed

  // Temporarily assume that the ellipse is in the xz-plane, with ic_axis_center in 
  // (h, 0, k), and rotated an angle alpha about the y-axis
  real h = ic_axis_center[x_local];//*(ic_axis_center + x_local);
  real k = ic_axis_center[y_local];//*(ic_axis_center + y_local);
  real b = *ic_axis_length;
  real a = calcShortAxisLength(t);
  
  real x0 = x[x_local]; 
  real x1 = x[y_local];
  real u = ((x0 - h) * *cos_alpha + (x1 - k) * *sin_alpha);
  real v = ((x0 - h) * *sin_alpha - (x1 - k) * *cos_alpha);
  

  if (short_min>0) //If the length is defined without direction everything is flipped for the posterior leaflet
  {
    v=-v; 
  }

  if (u<-b || b<u) 
  {
      return false;
  }

  //att definera är clip_pos, clip_width och scaleL (post och ant)
  //sen räkna ut ellipsL_width och ellipsR_width samt scaleR från det

  real v_edge;
  if (u<clip_pos * b-clip_width/2)
  {
      v_edge = scaleL * (a-short_min) * sqrt(1-pow((2*u-(2*clip_pos * b -clip_width-left_width))/(left_width),2)) + short_min*sqrt(1-pow(u/b,2));
  }
  else if (u>clip_pos * b+clip_width/2)
  {
      v_edge= scaleR * (a-short_min) * sqrt(1-pow((2*u-(2*clip_pos * b +clip_width+right_width))/(right_width),2)) + short_min*sqrt(1-pow(u/b,2));
  }
  else
  {
      return false;
  }
  
  if (v<v_edge)
  {
      return true;
  }
  else
  {
      return false;
  }
}


real Leaflet::signedOpeningArea(const real &t) const
{
  real sign = isInversed(t) ? -1.0 : 1.0;

  return sign * openingArea(t);
}

void Leaflet::setICAxisCenter(const real ic_axis_center[3])
{
  for(int i = 0; i < 3; i++)
  {
    this->ic_axis_center[i] = ic_axis_center[i];
  }
}