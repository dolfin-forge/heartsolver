//
// Author: Frida Svelander
//
// First added: 2017-12-20
// Last changed: 2017-12-20

#include "MitralValve.h" 

using namespace dolfin;
using namespace dolfin::unicorn;

MitralValve::MitralValve(
  const Leaflet &anterior_leaflet, 
  const Leaflet &posterior_leaflet):
    anterior_leaflet(anterior_leaflet), 
    posterior_leaflet(posterior_leaflet)
  {
  }

bool MitralValve::isOpen(const real* x, const real &t) const 
{
  // Find out on what side of the IC axis x is located
  bool is_anterior = true; // TODO
  
  if(is_anterior)
  {
    // x is on the anterior side of the IC axis
    if(anterior_leaflet.isInversed(t))
    {
      // The curvature of the anterior leaflet is inversed with respect to the
      // fully open state (on the same side of the IC axis as in the closed state)
      return false;
    }
    else 
    {
      // Check if x is inside the geometrical shape (ellipse?) defining the
      // anterior leaflet
      return anterior_leaflet.encapsulates(x, t);
    }
  }
  else 
  {
    // x is on the posterior side of the IC axis
    if(anterior_leaflet.isInversed(t))
    {
      return anterior_leaflet.forecloses(x, t) and
        posterior_leaflet.encapsulates(x, t);
    }
    else
    {
      return posterior_leaflet.encapsulates(x, t);
    }
  } 
}


