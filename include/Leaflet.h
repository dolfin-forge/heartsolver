// Class representing a leaflet in the mitral valve in the heart
// Used to define the inflow profile during diastole
// Currently assumes that the curvature of the leaflet is elliptic
// TODO: Allow for non-elliptic curvature?
//
// Author: Frida Svelander
//
// Modified by: Samuel Eriksson Lidbrink and Ludvig Lindström
//
// First added: 2017-12-10
// Last changed: 2021-03-08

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
            const real ic_axis_center[3],
            const real* ic_axis_length,
            real (*calcShortAxisLength)(const real &t),
            const real &short_axis_max,
            real cos_alpha, 
            real sin_alpha,
            const real clip_pos,
            const real clip_width,
            const real scale);

        // Copy constructor
        Leaflet(const Leaflet& other) :
          ic_axis_length(other.ic_axis_length),
          calcShortAxisLength(other.calcShortAxisLength),
          short_axis_max(other.short_axis_max),
          cos_alpha(other.cos_alpha),
          sin_alpha(other.sin_alpha),
          clip_pos(other.clip_pos),
          clip_width(other.clip_width),
          scale(other.scale),
          left_width(other.left_width),
          right_width(other.right_width),
          scaleL(other.scaleL),
          scaleR(other.scaleR),
          short_min(other.short_min)
        {
          // Deep copy of ic_axis_center
          ic_axis_center[0] = other.ic_axis_center[0];
          ic_axis_center[1] = other.ic_axis_center[1];
          ic_axis_center[2] = other.ic_axis_center[2];
        }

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

        // Function returning the area between the IC axis and the geometrical
        // shape (currently ellipse) defining the leaflet
        real openingArea(const real &t) const;

        // Function describing whether the area between the curvature of the
        // leaflet and the IC axis intersects the point x at time t
        // Currently assumes that the curvature is elliptic
        bool pointIsInsideOpening(const real *x, const real &t) const; 
        // TODO: rename 

        // Function returning the signed area [dm^2] between the IC axis and the geometrical
        // shape (currently ellipse) defining the leaflet
        // The area is negative if the leaflet is inversed
        real signedOpeningArea(const real &t) const;

        // Length of the leaflet short axis when the mitral valve is fully open
        real getMaxLength() const {return short_axis_max; }

        // Update the center of the Intercommissural (IC) axis
        void setICAxisCenter(const real ic_axis_center[3]);

      private:
        const real *ic_axis_length;   // Length [dm] of long (IC) axis in the mitral valve
        real ic_axis_center[3];       // Center of the elliptic leaflet 
                                      // (center of IC axis)

        real cos_alpha;               // The mitral valve is assumed to lie in a
        real sin_alpha;               // plane, and alpha is the angle between the IC axis
                                      // and the x-axis in the coordinate system  
                                      // of the plane

        const real *short_axis_dir;   // Normalized direction of short axis. From
                                      // center to max point

        // Function returning the length [dm] of the short axis at time t 
        real (*calcShortAxisLength)(const real &t); 

        const real short_axis_max;    // Length of the leaflet short axis when
                                      // the mitral valve is fully open 
        
        const real clip_pos;          //In relative scale from center (+1 is the right hand edge, -1 is left hand edge)

        const real clip_width;        //In dm

        const real scale;             //from matlab code based on length of the leaflet

        const real left_width;
        const real right_width;
        const real scaleL;
        const real scaleR;
        const real short_min;

    };
  }
}

#endif
