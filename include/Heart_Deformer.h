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
		     std::vector<MeshValues<double, Vertex,1>>& , 
		     std::vector<MeshValues<double, Vertex,1>>&
		     );
			    
      ~Heart_Deformer();
      
      void Mupdate(real t, 
		   Function& boolbc,
		   std::vector<Function*>& testmesh);
      
      
      
    private:
      std::map<std::size_t,std::vector<std::size_t> >::iterator ghost_iterator;
      double intervals[NO_SAMPLES]; 
      std::vector<MeshValues<double, Vertex,1>>& surf_mesh_funcs;
      std::vector<MeshValues<double, Vertex,1>>& velo_mesh_funcs;
    };
  }
}
#endif
