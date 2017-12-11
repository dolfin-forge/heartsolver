// Class representing the mitral valve in the heart
// Used to define the inflow profile during diastole
//
// Author: Frida Svelander
//
// First added: 2017-12-20
// Last changed: 2017-12-20

#ifndef __MITRAL_VALVE_H
#define __MITRAL_VALVE_H

#include <dolfin.h>
#include "Leaflet.h"

namespace dolfin 
{
  namespace unicorn
  {
    class MitralValve
    {
      public:
        MitralValve(
            const Leaflet &anterioir_leaflet, 
            const Leaflet &posterior_leaflet);

        bool isOpen(const real *x, const real &t) const;

      private:

        real ic_center[3]; // Center of intercommissural (IC) axis

        Leaflet anterior_leaflet; // Knows about anterior short axis
        Leaflet posterior_leaflet; // Knows about posterior short axis
    };
  }
}

#endif
