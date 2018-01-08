#include <dolfin.h>
#include "heart.h"
#include "MBC_Function.h"
#include "MitralValve.h"

#ifndef __INFLOW_PROFILE_H
#define __INFLOW_PROFILE_H

// Class describing direction and magnitude of inflow during diastole

namespace dolfin 
{
  namespace unicorn 
  {
    class InflowProfile : public MBC_Function
    {
      public:
        InflowProfile(
            Mesh& mesh, 
            const real& theta, 
            const real& phi, 
            const real& mag_velocity,
            const real& t, 
            const MitralValve *mitral_valve = NULL);

        void eval(real* values, const real* x) const;

        // bool mitralValveIsOpen(const real* x) const; 

        real getTime() const { return t; }
        void setTime(const real &t) { this->t = t; }

        const real* mag;
        const real* thetaInflow;
        const real* phiInflow;

      private:
        real t; // Current time, for time dependent BC (Frida)
        const MitralValve* mitral_valve; 
     };
  }
}

#endif
