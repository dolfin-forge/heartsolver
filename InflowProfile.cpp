#include <dolfin.h>
#include "InflowProfile.h"

using namespace dolfin;
using namespace dolfin::unicorn;

InflowProfile::InflowProfile(
    Mesh& mesh, 
    const real& theta, 
    const real& phi, 
    const real& mag_velocity,
    const real& t, 
    const MitralValve *mitral_valve): 
    Function(mesh)
{
  this->mag           = &mag_velocity;
  this->thetaInflow   = &theta; 
  this->phiInflow     = &phi;
  this->t             = t;
  this->mitral_valve  = mitral_valve;
}

// TODO: ok that the value is zero outside the open part?
// TODO: what is the alternative? To change the BC type to 
// TODO: wall?
void InflowProfile::eval(real* values, const real* x) const
{ 
  // Calculate time dependent opening of the mitral valve (Frida)
  bool isopen = 1;
  
  if(mitral_valve)
  {
    // There is a mitral valve object defining the opening 
    isopen = mitral_valve->isOpen(x, t);
  }

  real change = 1; // M_PI / 180;

  values[0] = isopen * (*mag) * cos(*phiInflow * change) * sin(*thetaInflow * change);
  values[2] = isopen * (*mag) * sin(*phiInflow * change) * sin(*thetaInflow * change);
  values[1] = isopen * (*mag) * cos(*thetaInflow * change);
}

// Time dependent opening of mitral valve
bool InflowProfile::mitralValveIsOpen(const real* x) const 
{
  // TODO: function pointer for different opening behaviour
  // TODO: accurate enough to ckech if the vertices/nodes are inside the 
  // TODO: open part of the mitral valve? What would be the alternative?
  // TODO: are inflow triangles (mitral valve triangles) always in a plane?
  // TODO: - does not seem so by looking at pat02_30fps in paraview
  // TODO: is the phase variable needed? can we assume that we only enter
  // TODO: this functio in diastole?

  return true;
}



/*
// Transform t to a value in [diastole_start, diastole_end]
real t_diastole = ...

// Centermost node of inflow triangles
unsigned int center_node_id = ...
real *inflow_center;
mesh->get()

// Assume that all inflow triangles are in the same plane as the centermost
// triangle
real *inflow_normal = ...

// Transform x to the coordinate system of the inflow plane
real *x_inflow =  ...

// Evaluate the functions that define the open part of the valve

// Assume one curve describing the anterior leaflet and one curve describing the
// posterior leaflet
// Assume that the two curves intersect in two nodes, connected by the
// intercommisural (IC) axis

// Check the sidedness of x with respect to the IC axis
// Compare "y coordinate" of the curve point and x for the same "x
// cooordinate" (point on the IC axis)

// Check position of anterior posterior leaflet curves (same or different
// sides of IC axis)

// Test if x is in the open part or not

// Check if x intersects the open part 
bool isinopening = true; // intersect x, opening; 

return isinopening;
}*/

