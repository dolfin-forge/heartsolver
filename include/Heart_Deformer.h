// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.

#include "Mesh_Deformer.h"
#include <map>
#include <stdlib.h>

// hermite basis functions
#ifndef __HEART_DEFORMER_H
#define __HEART_DEFORMER_H

namespace dolfin {
  namespace unicorn {
    class Heart_Deformer : public Mesh_Deformer {
    public:
      Heart_Deformer(Mesh&, 
		     std::vector<MeshFunction<double>*>& , 
		     std::vector<MeshFunction<double>*>&
		     );
			    
      ~Heart_Deformer();
      
      void Mupdate(real t, 
		   Function& boolbc,
		   std::vector<Function*>& testmesh);
      
      
      
    private:
      std::map<dolfin::size_t,std::vector<dolfin::size_t> >::iterator ghost_iterator;
      double intervals[NO_SAMPLES]; 
      std::vector<MeshFunction<double>*> surf_mesh_funcs;
      std::vector<MeshFunction<double>*> velo_mesh_funcs;
    };
  }
}
#endif
