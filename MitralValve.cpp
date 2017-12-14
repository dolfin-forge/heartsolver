// Author: Frida Svelander
//
// First added: 2017-12-20
// Last changed: 2017-12-20

#include "MitralValve.h" 

using namespace dolfin;
using namespace dolfin::unicorn;

MitralValve::MitralValve(
  const Leaflet &anterior_leaflet, 
  const Leaflet &posterior_leaflet, 
  const real &t, 
  const real *ic_axis_center, 
  const real *ic_axis_dir,
  Mesh &mesh):
    SubDomain(mesh), 
    anterior_leaflet(anterior_leaflet), 
    posterior_leaflet(posterior_leaflet),
    t(t),
    mesh(mesh)
  {
    for(int i = 0; i < 3; i++)
    {
      *(this->ic_axis_center + i) = *(ic_axis_center + i);  
      *(this->ic_axis_dir + i)    = *(ic_axis_dir + i);  
    }
  }

bool MitralValve::inside(const real* x, bool on_boundary) const
{
  // TODO: on_boundary?
  return isOpen(x);
}

real MitralValve::openingArea() const
{
  // TODO
  return 0.0;
}

bool MitralValve::isOpen(const real* x) const 
{
  // Find out on what side of the IC axis x is located
  bool x_is_anterior = true; // TODO
  
  if(x_is_anterior)
  {
    // x is on the anterior side of the IC axis
    return anterior_leaflet.encapsulates(x, t);
  }
  else 
  {
    // x is on the posterior side of the IC axis
    if(posterior_leaflet.encapsulates(x, t))
    {
      return anterior_leaflet.forecloses(x, t);
    }
 
    return false; 
  } 
}


