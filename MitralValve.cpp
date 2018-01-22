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
  mesh(mesh)
{
  for(int i = 0; i < 3; i++)
  {
    //*(this->ic_axis_center + i) = *(ic_axis_center + i);  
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
  return anterior_leaflet.openingArea(t_cycle) +
    posterior_leaflet.openingArea(t_cycle);
}

bool MitralValve::isOpen(const real* x) const 
{
  // TODO: the logic could be wrong for else, temporarily return true assuming
  // that the anterior leaflet is not inversed
  // Find out on what side of the IC axis x is located
  // printf("ic_axis_center[2]=%f x[2]=%f\n", 
  // ic_axis_center[2], *(x + 2));

  // Assumes IC axis is aligned with the z-axis, and that the mitral valve is
  // located in the xz-plane
  // bool x_is_anterior = *x > *ic_axis_center; // TODO

  // Find out on what side of the IC axis x is located 
  // Check dot product between the vector from the center to the point and 
  // the short axis
  uint x_local        = 2; // z-axis is the local x-axis, to make the coordinate
  uint z_local        = 0; // system right handed
  real v[3]           = {*(x + x_local) - *(ic_axis_center + x_local), 0.0, 
    *(x + z_local) - *(ic_axis_center + z_local)};
  real dot_prod       = v[0] * short_axis_dir[0] + v[1] * short_axis_dir[1] + v[2] *
                        short_axis_dir[2];

  bool x_is_anterior  = dot_prod < 0.0; 

    if(x_is_anterior)
    {
      // x is on the anterior side of the IC axis
      // printf("MitralValve::isOpen anterior\n");
      return anterior_leaflet.encapsulates(x, t_cycle);
    }
    else 
    {
      //printf("MitralValve::isOpen posterior\n");
      // x is on the posterior side of the IC axis
      if(posterior_leaflet.encapsulates(x, t_cycle))
      {
        // printf("MitralValve::isOpen posterior forecloses\n");
        return anterior_leaflet.forecloses(x, t_cycle);
      }

      return false; 
    } 
}


