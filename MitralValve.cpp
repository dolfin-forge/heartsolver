// Author: Frida Svelander
//
// First added: 2017-12-10
// Last changed: 2017-12-14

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
  // TODO: the logic could be wrong for else, temporarily return true assuming
  // that the anterior leaflet is not inversed
  // Find out on what side of the IC axis x is located
  // printf("ic_axis_center[2]=%f x[2]=%f\n", 
  // ic_axis_center[2], *(x + 2));
  bool x_is_anterior = *(x + 2) > ic_axis_center[2]; // TODO
  
  if(x_is_anterior)
  {
    // x is on the anterior side of the IC axis
   // printf("MitralValve::isOpen anterior\n");
   return anterior_leaflet.encapsulates(x, t);
  }
  else 
  {
    // printf("MitralValve::isOpen posterior\n");
    // x is on the posterior side of the IC axis
    if(posterior_leaflet.encapsulates(x, t))
    {
      return true;
      // return anterior_leaflet.forecloses(x, t);
    }
 
    return false; 
  } 
}


