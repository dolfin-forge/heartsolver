// Class representing the mitral valve in the heart
// Used to define the inflow profile during diastole
//
// Author: Frida Svelander
//
// First added: 2017-12-10
// Last changed: 2017-12-14

#ifndef __MITRAL_VALVE_H
#define __MITRAL_VALVE_H

#include <dolfin.h>
#include "Leaflet.h"

namespace dolfin 
{
  namespace unicorn
  {
    class MitralValve : public SubDomain
    {
      public:
        MitralValve(
            const Leaflet &anterioir_leaflet, 
            const Leaflet &posterior_leaflet, 
            const real &t, 
            const real *ic_axis_center, 
            const real *ic_axis_dir, 
            Mesh &mesh);

        // Checks if the point x is in the open part of the mitral valve
        bool isOpen(const real *x) const;

        // Redefine virtual inside method in the parent SubDomain class
        bool inside(const real* x, bool on_boundary) const;

        // Area of the currently open part of the mitral valve  
        real openingArea() const;
      
      private:

        real ic_axis_center[3];     // Center of intercommissural (IC) axis
        real ic_axis_dir[3];        // Normalized direction of IC axis

        Leaflet anterior_leaflet;   // Knows about anterior short axis
        Leaflet posterior_leaflet;  // Knows about posterior short axis

        const real &t;              // Current time in the simulation/heart cycle, 
                                    // TODO: who should keep track of this? 
        const Mesh &mesh;           // The mesh of which the mitral valve
                                    // opening is a subdomain
    };
  }
}

#endif
