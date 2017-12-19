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
  MBC_Function(mesh)
{
  this->mag           = &mag_velocity;
  this->thetaInflow   = &theta; 
  this->phiInflow     = &phi;
  this->t             = t;
  this->mitral_valve  = mitral_valve;
}

void InflowProfile::eval(real* values, const real* x) const
{ 
  // Calculate time dependent opening of the mitral valve (Frida)
  if((mitral_valve and mitral_valve->isOpen(x)) or !mitral_valve) 
  {
    real change = 1; // M_PI / 180; (Jeannette)

    real velocity_magnitude = 
      *mag / mitral_valve->openingArea(); // *mag is currently the mass flow 
                                          // rate. TODO: rename

    values[0] = velocity_magnitude * cos(*phiInflow * change) * 
      sin(*thetaInflow * change);
    values[2] = velocity_magnitude * sin(*phiInflow * change) * 
      sin(*thetaInflow * change);
    values[1] = velocity_magnitude * cos(*thetaInflow * change); 
  }
  else 
  {
    // There is a mitral valve object defining the opening, but x is not in the 
    // open part of the valve. Set the velocity to the mesh velocity
    MBC_Function::eval(values, x);
  }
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

