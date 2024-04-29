//written by Jeannette Spühler 2010
//First added:  2011-07-25
//Last change: 2012-03-15

//SurfaceDistribution takes care of the mesh distribution in the parallel setting.
//The original, roughest mesh is read by each processor and each vertex on the new mesh is mapped to its corresponding face in the original mesh.
//Two parameters s and u has to be calculated which define the relation between the vertex v and the egde vertices v1, v2 and v3 of the element it belongs to.
//v-v1 = k*(v2 - v1) x (v3 - v1)+s*(v2-v1)+u*(v3-v1) where s and u in [0,1] and k =0.

#include <map>
#include <vector>

#include <dolfin/mesh/IntersectionDetector.h>
#include <dolfin/mesh/BoundaryMesh.h>
#include <dolfin/common/Array.h>
#include <dolfin/mesh/MeshFunction.h>

#include "heart.h"

#ifndef __SURFACE_DISTRIBUTION_H
#define __SURFACE_DISTRIBUTION_H

//To be able to use LAPACK function dgesv
//extern "C" {
//  void dgesv_(int *N, int *NRHS, double *A, int *LDA, int *IPIV, double *B, int *LDB, int* INFO );
//}

namespace dolfin
{
  namespace unicorn {
    /// This class implements distribution of the surface mesh. 
    
    typedef struct{
      dolfin::uint v1;
      dolfin::uint v2;
      dolfin::uint v3;
    } EdgeVertex;
    
    typedef struct{
      real surfacecoor; 
      real velocoor;
    } ZCoor;
        
    class SurfaceDistribution
    {
    public:
      SurfaceDistribution(Mesh& mesh, 
			  std::vector<MeshFunction<double>*>& ,
			  std::vector<MeshFunction<double>*>& ,
			  MeshFunction<dolfin::uint>& ,
			  MeshFunction<dolfin::uint>& ,
			  dolfin::uint&,
			  dolfin::uint&,
			  Function& boolbc, 
			  Form& fform, 
			  Function&,
			  real* , 
			  dolfin::uint& , 
			  dolfin::uint&,
			  Function&, 
			  real);

      ~SurfaceDistribution();

      //Every core read in all surfaces
      void readsurface(Mesh&, 
		       std::vector<MeshFunction<double>*>&, 
		       std::vector<MeshFunction<double>*>& , 
		       double*);


      //The mapping of the new vertices to the 
      void findbyDetectorRobust(Mesh& , 
				BoundaryMesh&, 
				Mesh&, 
				BoundaryMesh& ,
				real,				
				std::vector<dolfin::uint>::iterator& ,
				real*, 
				real* , 
				real* , 
				real , 
				real , 
				real, 
				real , 
				std::vector<dolfin::uint>& , 
				MeshFunction<real>& , 
				MeshFunction<real>&, 
				MeshFunction<real>&, 
				std::map<dolfin::uint,EdgeVertex>&, 
				Function&,
				Function&,
				MeshFunction<dolfin::uint>&,
				Function&);
      
      void findSurface(Mesh& , 
		       BoundaryMesh&, 
		       Mesh&, 
		       BoundaryMesh& ,
		       real,				
		       std::vector<dolfin::uint>::iterator& ,
		       Function&,
		       Function&,
		       MeshFunction<dolfin::uint>&,
		       real& z_outflow_apex);
      
      //The information of surface meshes attached to vertices are converted to information attached to surface elements
      void preparesurface(MeshFunction<dolfin::uint>&,
			  MeshFunction<dolfin::uint>& , 
			  BoundaryMesh& , 
			  Mesh&, 
			  std::map<dolfin::uint, dolfin::uint >&,
			  Function&);

      //Define new surface and velocity functions
      void defineSurfaceFunctions(Mesh& , 
				  Mesh& ,
				  std::vector<MeshFunction<double>*>& , 
				  std::vector<MeshFunction<double>*>& ,
				  std::vector<MeshFunction<double>*>& , 
				  std::vector<MeshFunction<double>*>& ,
				  double* ,
				  std::map<dolfin::uint,EdgeVertex>::iterator& , 
				  real* ,
				  real* ,
				  real* , 
				  real* , 
				  real* , 
				  real* , 
				  real , 
				  real , 
				  MeshFunction<real>& , 
				  MeshFunction<real>&,
				  MeshFunction<real>&,
				  Function& boolbc);
      
      //Marking all vertices on boundary with one
      void BoundaryBC(Form& ,
		      Mesh& mesh, 
		      Function& markbc, 
		      uint*);
      

  
    private: 
      std::vector<MeshFunction<double>*> surf_mesh_funcs_old;
      std::vector<MeshFunction<double>*> velo_mesh_funcs_old;
           
      std::map<dolfin::uint,EdgeVertex> vertex_tree; //saves vertex as key and vertices on original facet are attached
      std::map<dolfin::uint,EdgeVertex>::iterator MapIterator;
      std::vector<dolfin::uint>::iterator Iter;
      
      std::vector<dolfin::uint> missing;
      std::vector<dolfin::uint>::iterator itmissing;
      std::map<dolfin::uint, std::vector<dolfin::uint> > send_to_owner;
      std::map<dolfin::uint, dolfin::uint > receive_surface;
            
      real points[DIM*DIM];
      real diff_vu[DIM], diff_wu[DIM];
      real s, u, s_nenner, s_zahler;

      real surf_points[DIM];
      real velopoints[DIM];
      real diff_vu_velo[DIM],diff_wu_velo[DIM];
 			
    };
  }
}

#endif
