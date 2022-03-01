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
            const real& phi_inflow, 
            const real& mass_flow_rate, 
            const MitralValve *mitral_valve = NULL);

        void eval(real* values, const real* x) const;

        const real* mass_flow_rate;
        const real* theta;
        const real* phi_inflow;

      private:
        const MitralValve* mitral_valve;
     };
  }
}

#endif
