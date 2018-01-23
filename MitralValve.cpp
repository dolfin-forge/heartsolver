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
    const real &t_cycle, 
    const real *ic_axis_center, 
    const real *ic_axis_dir,
    const real *short_axis_dir,
    Mesh &mesh):
  SubDomain(mesh), 
  anterior_leaflet(anterior_leaflet), 
  posterior_leaflet(posterior_leaflet),
  t_cycle(t_cycle),
  ic_axis_center(ic_axis_center),
  ic_axis_dir(ic_axis_dir),
  short_axis_dir(short_axis_dir),
  mesh(mesh)
{
}

bool MitralValve::inside(const real* x, bool on_boundary) const
{
  // TODO: on_boundary?
  return isOpen(x);
}

real MitralValve::openingArea() const
{
  return anterior_leaflet.openingArea(t_cycle) +
    posterior_leaflet.openingArea(t_cycle);
}

bool MitralValve::isOpen(const real* x) const 
{
  // TODO: the logic could be wrong for else, temporarily return true assuming
  // that the anterior leaflet is not inversed

  // Find out on what side of the IC axis x is located 
  // Check dot product between the vector from the IC axis center to the point 
  // and the short axis
  // Assumes that the mitral valve is located in the xz-plane, and that
  // short_axis_dir is directed from the IC axis center to the "top" of the 
  // posterior leaflet
  real v[3] = {*x - *(ic_axis_center), 0.0, *(x + 2) - *(ic_axis_center + 2)};
  real dot_prod = v[0] * short_axis_dir[0] + v[2] * short_axis_dir[2];

  bool x_is_anterior  = dot_prod < 0.0; 

  /*
     uint x_local = 2; // z-axis is the local x-axis, to make the coordinate
     uint y_local = 0; // system right handed

     real h    = *(ic_axis_center + x_local);
     real k    = *(ic_axis_center + y_local);
     real x0   = *(x + x_local);
     real x1   = *(x + y_local); 

     real v[2]           = {x0 - h, x1 - k};
     real dot_prod       = v[0] * short_axis_dir[x_local] + v[1] * short_axis_dir[y_local];
   */

  if(x_is_anterior)
  {
    // x is on the anterior side of the IC axis 
    return anterior_leaflet.encapsulates(x, t_cycle);
  }
  else 
  {
    // x is on the posterior side of the IC axis
    if(posterior_leaflet.encapsulates(x, t_cycle))
    {
      // printf("MitralValve::isOpen posterior forecloses\n");
      return anterior_leaflet.forecloses(x, t_cycle);
    }

    return false; 
  } 
}


