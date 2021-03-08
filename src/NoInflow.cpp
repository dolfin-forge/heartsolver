//
// Created by Samuel and Ludvig on 2021-03-24.
//

#include <dolfin.h>
#include "NoInflow.h"

using namespace dolfin;
using namespace dolfin::unicorn;

NoInflow::NoInflow(
        Mesh& mesh,
        const MitralValve *mitral_valve):
        MBC_Function(mesh)
{
    this->mitral_valve    = mitral_valve;
}

void NoInflow::eval(real* values, const real* x) const
{
    // Calculate time dependent opening of the mitral valve (Frida)
    message("................. In NoInflow::eval ................");


    if(mitral_valve and (mitral_valve->isOpen(x)))
    {}
    else
    {
        MBC_Function::eval(values, x);
    }
}
