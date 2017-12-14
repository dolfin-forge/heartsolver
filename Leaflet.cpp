// Author: Frida Svelander
//
// First added: 2017-12-20
// Last changed: 2017-12-20

#include "Leaflet.h"

using namespace dolfin;
using namespace dolfin::unicorn;


Leaflet::Leaflet(
    const real* ic_axis_center,
    real (*calcShortAxisLength)(const real &t))
{
  for(int i = 0; i < 3; i++)
  {
    *(this->center + i) = *(ic_axis_center + i);  
  }

  this->calcShortAxisLength = calcShortAxisLength;
}


bool Leaflet::encapsulates(const real *x, const real &t) const
{

  if(isInversed(t))
  {
    // The curvature of the leaflet is inversed with respect to the
    // fully open state
    return false;
  }
  else 
  {
    // Check if x is pointIsInside the geometrical shape (currently ellipse) defining
    // the leaflet
    return pointIsInsideOpening(x, t);
  }
}

bool Leaflet::forecloses(const real *x, const real &t) const
{

  if(!isInversed(t))
  {
    // The curvature of the leaflet is not inversed with respect to the
    // fully open state 
    return false;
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

  // TODO: translate coordinates
  real x_local[2];
  real center_local[2];

  return (x_local[0] - center_local[0]) * (x_local[0] - center_local[0]) + 
    (x_local[1] - center_local[1]) * (x_local[1] - center_local[1]) < 1.0; 

}

void Leaflet::calcShortAxisEndPoint(real *p, const real &t) const
{
  // Calculate length of the short axis at time t
  const real short_axis_length = calcShortAxisLength(t);

  // Calculate position of the short axis end point at time t
  for(int i = 0; i < 3; i++)
  {
    *(p + i) = center[i] + short_axis_length * short_axis_dir[i];  
  }
}

bool Leaflet::isInversed(const real &t) const
{
  // The leaflet is in an inverse position if the short axis end point is on the
  // same side of the long axis as it is in the fully closed state
  // TODO: use function for dot product and subtraction

  real short_axis[3];
  calcShortAxisEndPoint(short_axis, t);

  real dot_prod = 0.0;

  for(int i = 0; i < 3; i++)
  {
    short_axis[i] -= center[i];
    dot_prod += short_axis[i] * short_axis_dir[i]; 
  }

  return dot_prod < 0.0;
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
