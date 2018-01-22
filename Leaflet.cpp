// Author: Frida Svelander
//
// First added: 2017-12-10
// Last changed: 2017-12-14

#include "Leaflet.h"

using namespace dolfin;
using namespace dolfin::unicorn;


Leaflet::Leaflet(
    const real* ic_axis_center,
    const real* ic_axis_length,
    real (*calcShortAxisLength)(const real &t), 
    const real *cos_alpha,
    const real *sin_alpha):
    center(ic_axis_center),
    ic_axis_length(ic_axis_length), 
    cos_alpha(cos_alpha), 
    sin_alpha(sin_alpha)
{
  /*for(int i = 0; i < 3; i++)
  {
    *(this->center + i) = *(ic_axis_center + i);  
  }*/

  this->calcShortAxisLength = calcShortAxisLength;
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

bool Leaflet::pointIsInsideOpening(const real *x, const real &t) const 
{
  // Assume that the leaflet curvature and the IC axis enclose a half-ellipse
  // with center in the center of the IC axis
  // Assume it is known that x is on the same side of the IC axis as the 
  // half-ellipse

  uint x_local = 2; // z-axis is local x-axis, to make the coordinate system
  uint z_local = 0; // right handed

  // Temporarily assume that the ellipse is in the xz-plane, with center in 
  // (h, 0, k), and rotated an angle alpha about the y-axis
  real h = *(center + x_local);
  real k = *(center + z_local);
  real a = calcShortAxisLength(t);
  real b = *ic_axis_length;

  
  real x0 = x[x_local]; 
  real x1 = x[z_local];
  real u = ((x0 - h) * *cos_alpha + (x1 - k) * *sin_alpha) / b;
  real v = ((x0 - h) * *sin_alpha - (x1 - k) * *cos_alpha) / a;

  return u * u + v * v < 1.0;  

  // return ((x[0] - h) / a) * ((x[0] - h) / a) + ((x[2] - k) / b) * ((x[2] -
  //      k) / b) < 1.0; 
}

real Leaflet::signedOpeningArea(const real &t) const
{
  real sign = isInversed(t) ? -1.0 : 1.0;

  return sign * openingArea(t);
}

real Leaflet::openingArea(const real &t) const
{
  // Currently assumes that the geometrucal shape defining the leaflet is
  // described by a half ellipse
  real short_axis_length = calcShortAxisLength(t);

  return 0.5 * DOLFIN_PI * *ic_axis_length * short_axis_length;  
}

/*
void Leaflet::calcShortAxisEndPoint(real *p, const real &t) const
{
  // Calculate length of the short axis at time t
  const real short_axis_length = calcShortAxisLength(t);

  // Calculate position of the short axis end point at time t
  for(int i = 0; i < 3; i++)
  {
    *(p + i) = *(center + i) + short_axis_length * short_axis_dir[i];  
  }
}*/

bool Leaflet::isInversed(const real &t) const
{
  // The leaflet is in an inverse position if the short axis length is negative

  real short_axis_length = calcShortAxisLength(t);
  return short_axis_length < 0.0; 
}












/*
// TODO: move to appropriate file or find equivalent implementation
real Leaflet::dot(const real *x, const real *y, int dim) const 
{
real dot = 0.0;

for(int i = 0; i < dim; i++)
{
dot += *(x + i) * *(y + i);
}

return dot;
}
 */
