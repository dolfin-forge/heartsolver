//
// Created by Samuel and Ludvig on 2021-03-24.
//

#include <dolfin.h>
#include "heart.h"
#include "MBC_Function.h"
#include "MitralValve.h"

#ifndef __NOINFLOW_H
#define __NOINFLOW_H


// Class closing non-open parts of the mitral valve

namespace dolfin
{
    namespace unicorn
    {
        class NoInflow : public MBC_Function
        {
        public:
            NoInflow(
                    Mesh& mesh,
                    const MitralValve *mitral_valve = NULL);

            void eval(real* values, const real* x) const;

        private:
            const MitralValve* mitral_valve;
        };
    }
}

#endif