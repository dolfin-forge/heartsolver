// Class representing a leaflet in the mitral valve in the heart
// Used to define the inflow profile during diastole
// Currently assumes that the curvature of the leaflet is elliptic
//
// Author: Frida Svelander
//
// First added: 2017-12-10
// Last changed: 2017-12-14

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
        Leaflet(
        const real* ic_axis_center,
        real (*calcShortAxisLength)(const real &t));

        // Function describing whether the point x is encapsulated by the
        // curvature of the leaflet at time t
        // Relevant for a non-inversed leaflet
        bool encapsulates(const real *x, const real &t) const;

        // Function describing whether the point x is foreclosed by the
        // curvature of the leaflet at time t
        // Relevant for an inversed leaflet
        bool forecloses(const real *x, const real &t) const;

        // Function describing whether the curvature of the leaflet is inversed with respect
        // to its shape in a fully opened mitral valve  
        bool isInversed(const real &t) const;

        // Function describing whether the area between the curvature of the
        // leaflet and the IC axis intersects the point x at time t
        // Currently assumes that the curvature is elliptic
        bool pointIsInsideOpening(const real *x, const real &t) const; 
        // TODO: rename 

      private:
        // real long_axis;               // Length of long (IC) axis in the mitral valve
        // real long_axis_dir[3];        // Normalized length of IC axis in the
                                      // mitral valve

        real center[3];               // Center of the elliptic leaflet 
                                      // (center of IC axis)

        // real short_axis_min;          // Length of short axis in the fully closed state
        //real short_axis_max;          // Length of short axis in the fully open state
        real short_axis_dir[3];       // Normalized direction of short axis. From
                                      // center to max point

        // Function returning the length of the short axis at time t 
        real (*calcShortAxisLength)(const real &t); 
    
        // Function calculating the short axis end point p at time t 
        void calcShortAxisEndPoint(real *p, const real &t) const;

    };
  }
}

#endif
