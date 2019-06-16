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
    const real ic_axis_center[3], 
    const real *ic_axis_dir,
    const real *short_axis_dir,
    Mesh &mesh):
  SubDomain(mesh), 
  anterior_leaflet(anterior_leaflet), 
  posterior_leaflet(posterior_leaflet),
  t_cycle(t_cycle),
  ic_axis_dir(ic_axis_dir),
  short_axis_dir(short_axis_dir),
  mesh(mesh)
{
  for(int i = 0; i < 3; i++)
  {
    this->ic_axis_center[i] = ic_axis_center[i]; 
  }

  opening_area = 0.0;
}

bool MitralValve::inside(const real* x, bool on_boundary) const
{
  // TODO: on_boundary?
  return isOpen(x);
}

bool MitralValve::isOpen(const real* x) const 
{

  return true; 

  // Find out on what side of the IC axis x is located 
  if(!pointIsPosterior(x))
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

real MitralValve::openingArea() const
{
  return anterior_leaflet.openingArea(t_cycle) +
    posterior_leaflet.openingArea(t_cycle);
}

bool MitralValve::pointIsPosterior(const real* x) const 
{
  // Check dot product between the vector from the IC axis center to the point 
  // and the short axis
  // Assumes that the mitral valve is located in the xz-plane, and that
  // short_axis_dir is directed from the IC axis center to the "top" of the 
  // posterior leaflet
  real v[3] = {*x - *(ic_axis_center), 0.0, *(x + 2) - *(ic_axis_center + 2)};
  real dot_prod = v[0] * short_axis_dir[0] + v[2] * short_axis_dir[2];

  bool x_is_posterior  = dot_prod > 0.0; 

  return x_is_posterior;
}

void MitralValve::updateICAxisCenter(const real* inflow_center)
{
  // Assumes that dim(inflow_center) = 3

  // Distance to IC axis center from the center of the inflow triangles
  // Assuming that the posterior leaflet is longer than the anterios leaflet
  // at their respective maximum 
  real delta_center = -0.5 * (posterior_leaflet.getMaxLength() -
    anterior_leaflet.getMaxLength()); 

  for(unsigned int i = 0; i < 3; i++)
  {
    ic_axis_center[i] = *(inflow_center + i) + delta_center * short_axis_dir[i];
  }

  // Update IC axis center of the two leaflets of the mitral valve
  anterior_leaflet.setICAxisCenter(ic_axis_center);
  posterior_leaflet.setICAxisCenter(ic_axis_center);
}

void MitralValve::updateOpeningArea()
{
  opening_area = openingArea();
}

void MitralValve::setOpeningArea(const real &area)
{
  opening_area = area;
}

void MitralValve::getICAxisCenter(real ic_axis_center[3]) const
{
  for(int i = 0; i < 3; i++)
  {
    ic_axis_center[i] = this->ic_axis_center[i];
  }
}
