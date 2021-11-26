#ifndef __INIT_H
#define __INIT_H

#include <dolfin.h>

namespace dolfin
{
    
  void heartsolver_init(int& argc, char* argv[], Mesh& mesh, 
		      Checkpoint& chkp, long& w_limit, 
		      int& iter, Mesh*& structure_mesh);

}
#endif
