// Class representing a leaflet in the mitral valve in the heart
// Used to define the inflow profile during diastole
// Currently assumes that the curvature of the leaflet is elliptic
//
// Author: Frida Svelander
//
// First added: 2017-12-20
// Last changed: 2017-12-20

#ifndef __LEAFLET_H
#define __LEAFLET_H

#include <dolfin.h>

namespace dolfin 
{
  namespace unicorn
  {
    class Leaflet
    {
      public:
        Leaflet();

        // Function describing wether the point x is encapsulated by the
        // curvature of the leaflet at time t
        bool encapsulates(const real *x, const real &t) const;

        // Function describing wether the point x is foreclosed by the
        // curvature of the leaflet at time t 
        bool forecloses(const real *x, const real &t) const { return
          !encapsulates(x, t); }

        // Function describing wether the curvature of a leaflet is inversed with respect
        // to its shape in a fully opened mitral valve  
        bool isInversed(const real &t) const;

      private:
        real tmp;
        // Function describing curvature and movement
        // IC axis points?
        // Type? anterior/posterior?
    };
  }
}

#endif
