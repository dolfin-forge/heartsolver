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
    real (*calcShortAxisLength)(const real &t)):
    center(ic_axis_center),
    ic_axis_length(ic_axis_length)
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

  // Temporarily assume that the ellipse is axis aligned in the xz-plane
  // with fixed axis lengths
  real h = *center;
  real k = *(center + 2);
  real a = calcShortAxisLength(t);
  real b = *ic_axis_length;
 
  //printf("Leaflet::pointIsInsideOpening h=%f k=%f a=%f b=%f t = %f x=[%f %f %f]\n", 
   //h, k, a, b, t, *x, *(x + 1), *(x + 2));

  return ((x[0] - h) / a) * ((x[0] - h) / a) + ((x[2] - k) / b) * ((x[2] -
        k) / b) < 1.0; 

  // TODO: translate coordinates
  /*real x_local[2];
    real center_local[2];

    return (x_local[0] - center_local[0]) * (x_local[0] - center_local[0]) + 
    (x_local[1] - center_local[1]) * (x_local[1] - center_local[1]) < 1.0; 
   */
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

void Leaflet::calcShortAxisEndPoint(real *p, const real &t) const
{
  // Calculate length of the short axis at time t
  const real short_axis_length = calcShortAxisLength(t);

  // Calculate position of the short axis end point at time t
  for(int i = 0; i < 3; i++)
  {
    *(p + i) = *(center + i) + short_axis_length * short_axis_dir[i];  
  }
}

bool Leaflet::isInversed(const real &t) const
{
  // The leaflet is in an inverse position if the short axis end point is on the
  // same side of the long axis as it is in the fully closed state
  // TODO: use function for dot product and subtraction

  real short_axis_length = calcShortAxisLength(t);
  return short_axis_length < 0.0; 

/*
  real short_axis[3];
  calcShortAxisEndPoint(short_axis, t);

  real dot_prod = 0.0;

  for(int i = 0; i < 3; i++)
  {
    short_axis[i] -= *(center + i);
    dot_prod += short_axis[i] * short_axis_dir[i]; 
  }

  return dot_prod < 0.0; */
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
