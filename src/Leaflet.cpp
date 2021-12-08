// Author: Frida Svelander
//
// First added: 2017-12-10
// Last changed: 2017-12-14

#include "Leaflet.h"

using namespace dolfin;
using namespace dolfin::unicorn;

Leaflet::Leaflet(
    const real ic_axis_center[3],
    const real* ic_axis_length,
    real (*calcShortAxisLength)(const real &t),
    const real &short_axis_max,
    const real *cos_alpha,
    const real *sin_alpha):
    ic_axis_length(ic_axis_length),
    short_axis_max(short_axis_max),
    cos_alpha(cos_alpha), 
    sin_alpha(sin_alpha)
{
  this->calcShortAxisLength = calcShortAxisLength;

  for(int i = 0; i < 3; i++)
  {
    this->ic_axis_center[i] = ic_axis_center[i];
  }
}


bool Leaflet::encapsulates(const real *x, const real &t) const
{
  // Assumes that x is on the same side of the IC axis as the geometircal shape 
  // (currently ellipse) defining the leaflet is when it is not inversed
  // Returns true if x is inside the geometrical shape and if the leaflet is not 
  // inversed
  
  if(isInversed(t))
  {
    // The curvature of the leaflet is inversed with respect to the
    // fully open state
    return false;
  }
  else 
  {
    // Check if x is inside the geometrical shape (currently ellipse) defining
    // the leaflet
    return pointIsInsideOpening(x, t);
  }
}

bool Leaflet::forecloses(const real *x, const real &t) const
{
  // Assumes that x is on the posterior side of the IC axis
  // Returns true if the leaflet is not inversed, or if the leaflet is inversed
  // and x is outside the geometrical shape (currently ellipse) defining the leaflet
  // Useful only for the anterior leaflet

  if(!isInversed(t))
  {
    // The curvature of the leaflet is not inversed with respect to the
    // fully open state 
    return true;
  }
  else 
  {
    // Check if x is outside the geometrical shape (currently ellipse) defining
    // the leaflet
    return !pointIsInsideOpening(x, t);
  }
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

  return 0.5 * DOLFIN_PI * *ic_axis_length * short_axis_length;  
}

bool Leaflet::pointIsInsideOpening(const real *x, const real &t) const 
{
  // Assume that the leaflet curvature and the IC axis enclose a half-ellipse
  // with ic_axis_center in the ic_axis_center of the IC axis
  // Assume it is known that x is on the same side of the IC axis as the 
  // half-ellipse

  std::size_t x_local = 2; // z-axis is local x-axis, to make the coordinate system
  std::size_t y_local = 0; // right handed

  // Temporarily assume that the ellipse is in the xz-plane, with ic_axis_center in 
  // (h, 0, k), and rotated an angle alpha about the y-axis
  real h = ic_axis_center[x_local];//*(ic_axis_center + x_local);
  real k = ic_axis_center[y_local];//*(ic_axis_center + y_local);
  real b = *ic_axis_length;
  real a = calcShortAxisLength(t);
  
  real x0 = x[x_local]; 
  real x1 = x[y_local];
  real u = ((x0 - h) * *cos_alpha + (x1 - k) * *sin_alpha) / b;
  real v = ((x0 - h) * *sin_alpha - (x1 - k) * *cos_alpha) / a; //TODO: a = 0?!

  return u * u + v * v < 1.0;  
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









