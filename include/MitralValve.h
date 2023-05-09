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
            const real &t_cycle, 
            const real ic_axis_center[3], 
            const real *ic_axis_dir,
            const real *short_axis_dir,
            Mesh &mesh);
 
        // Redefine virtual inside method in the parent SubDomain class
        bool inside(const real* x, bool on_boundary) const;
        
        // Checks if the point x is in the open part of the mitral valve
        bool isOpen(const real *x) const;

        // Area [dm^2] of the currently open part of the mitral valve  
        real openingArea() const;

        // Checks if the point x is on the same side of the IC axis as the
        // posterior leaflet
        bool pointIsPosterior(const real* x) const; 

        // Update time in current cycle
        void updateTime(const real &t) {t_cycle = t; }
    
        // Update the center of the IC axis, given the center of the inflow
        // triangles in the heart geometry
        void updateICAxisCenter(const real* inflow_center);

        // Update the opening area from a MV model
        void updateOpeningArea();

        // Set the opening area
        void setOpeningArea(const real &area);

        real getOpeningArea() const {return opening_area;}
        
        // real getVelocity() const {return velocity_atrium;} Marwin
        
        // Center of the Intercommissural (IC) axis of the mitral valve
        void getICAxisCenter(real ic_axis_center[3]) const;

      private:

        real ic_axis_center[3];     // Center of intercommissural (IC) axis
        const real *ic_axis_dir;    // Normalized direction of IC axis.
                                    // Direction that makes the local coordinate
                                    // system of the MV "plane" right handed,  
                                    // assuming that short_axis_dir is the 
                                    // y-axis in the local coordinate system
                                    // Or, direction of the ic axis pointing
                                    // towards the anterolateral commissure
        const real *short_axis_dir; // Normalized direction of short axis. 
                                    // From ic_axis_center to the "top" of the
                                    // posterior leaflet

        Leaflet anterior_leaflet;   // Knows about anterior short axis
        Leaflet posterior_leaflet;  // Knows about posterior short axis

        real t_cycle;               // Time in the current heart cycle
                                    // Assumes that t_cycle is zero at the start
                                    // of diastole
                                    // TODO: who should keep track of this? 
        const Mesh &mesh;           // The mesh of which the mitral valve
                                    // opening is a subdomain
        real opening_area;          // Area of MV opening

        // real velocity_atrium;       // Marwin
    };
  }
}

#endif
