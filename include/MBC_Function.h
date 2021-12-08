// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.


// Modified by 
// Jeannette Spühler 2011-02-10
// Last changed: 2012-03-15

// Moving Boundary Condition Function
#include <dolfin/function/Function.h>
#include <dolfin/mesh/Mesh.h>
#include <dolfin.h>
#include <dolfin/fem/UFC.h>
#include <dolfin/fem/Form.h>
#include <dolfin.h>

#ifndef __MBC_FUNCTION_H
#define __MBC_FUNCTION_H

namespace dolfin {
  namespace unicorn {
    class MBC_Function : public Function
    {
    public:
      
      MBC_Function(Mesh& mesh);
      
      void eval(real* values, const real* p) const;
      
      void init(Function& W, Form& form);
      
      Function* W;
      Form* form;
      std::size_t *mbc_indices; 
      
    };
 }
}
#endif
