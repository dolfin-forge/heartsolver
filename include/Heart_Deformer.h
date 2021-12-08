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
<<<<<<< HEAD
      std::map<std::size_t,std::vector<std::size_t> >::iterator ghost_iterator;
=======
      std::map<dolfin::uint,std::vector<dolfin::uint> >::iterator ghost_iterator;
>>>>>>> ea8f63f8576ba99902367fe117ca18713096d616
      double intervals[NO_SAMPLES]; 
      std::vector<MeshFunction<double>*> surf_mesh_funcs;
      std::vector<MeshFunction<double>*> velo_mesh_funcs;
    };
  }
}
#endif
