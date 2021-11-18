#ifndef H_MESH_DEFORMER_H
#define H_MESH_DEFORMER_H
#include <map>
#include <stdlib.h>

#include <dolfin/mesh/Mesh.h>

using namespace dolfin;

class Mesh_Deformer {
  public:
	  Mesh_Deformer(Mesh& mesh) : mesh(mesh) {}
	  virtual ~Mesh_Deformer() {}

	  //virtual void update(real t, Mesh& mesh) = 0;
	  virtual void Mupdate(real t, 
			       //			       std::map<dolfin::size_t, std::vector<dolfin::size_t> > & send_ghost, 
			       Function& boolbc,
			       std::vector<Function*>& testmesh) = 0;

	protected:
	  Mesh& mesh;
};

#endif
