#include <dolfin.h>
#include "InflowProfile.h"

using namespace dolfin;
using namespace dolfin::unicorn;

InflowProfile::InflowProfile(
    Mesh& mesh, 
    const real& theta, 
    const real& phi, 
    const real& mass_flow_rate,
    const MitralValve *mitral_valve): 
  MBC_Function(mesh)
{
  this->mass_flow_rate  = &mass_flow_rate;
  this->theta           = &theta; 
  this->phi             = &phi;
  this->mitral_valve    = mitral_valve;
}

void InflowProfile::eval(real* values, const real* x) const
{ 
  // Calculate time dependent opening of the mitral valve (Frida)
    message("................. In InflowProfile::eval ................");

  
  bool dirichlet = true;
  if (dirichlet){

    // real velocity_magnitude = *mass_flow_rate/BLOOD_DENSITY/mitral_valve->getOpeningArea(); // mitral_valve->openingArea();
    real velocity_magnitude = -10.0; // Marwin

    message("InflowProfile::eval opening area: %.6f", mitral_valve->getOpeningArea());
 
    values[0] = velocity_magnitude * cos(*phi) * sin(*theta);
    values[2] = velocity_magnitude * sin(*phi) * sin(*theta);
    values[1] = velocity_magnitude * cos(*theta);
  }

  if(mitral_valve and mitral_valve->isOpen(x)) 
  {
      bool dirichlet = true;
      if (dirichlet){

        real velocity_magnitude = *mass_flow_rate/BLOOD_DENSITY/mitral_valve->getOpeningArea(); // mitral_valve->openingArea();

	// real velocity_magnitude = 10.0; // Marwin - Set velocity to something high to see if it impacts results

        message("InflowProfile::eval opening area: %.6f", mitral_valve->getOpeningArea());

        values[0] = velocity_magnitude * cos(*phi) * sin(*theta);
        values[2] = velocity_magnitude * sin(*phi) * sin(*theta);
        values[1] = velocity_magnitude * cos(*theta);

      }

  }
  else
  {
    // There might be a mitral valve object defining the opening, but x is not in the 
    // open part of the valve. Set the velocity to the mesh velocity
    MBC_Function::eval(values, x);
  }
}

