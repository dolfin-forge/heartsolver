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
#include <dolfin/mesh/MeshFunction.h>

#include "heart.h"

#ifndef __SURFACE_DISTRIBUTION_H
#define __SURFACE_DISTRIBUTION_H

//To be able to use LAPACK function dgesv
extern "C" {
  void dgesv_(int *N, int *NRHS, double *A, int *LDA, int *IPIV, double *B, int *LDB, int* INFO );
}

namespace dolfin
{
  namespace unicorn {
    /// This class implements distribution of the surface mesh. 
    
    typedef struct{
      std::size_t v1;
      std::size_t v2;
      std::size_t v3;
    } EdgeVertex;
    
    typedef struct{
      real surfacecoor; 
      real velocoor;
    } ZCoor;
        
    class SurfaceDistribution
    {
    public:
      SurfaceDistribution(Mesh& mesh, 
			  std::vector<MeshValues<real, Vertex, 1>>& ,
			  std::vector<MeshValues<real, Vertex, 1>>& ,
			  MeshFunction<std::size_t>& ,
			  MeshFunction<std::size_t>& ,
			  std::size_t&,
			  std::size_t&,
			  Function& boolbc, 
			  Form& fform, 
			  Function&,
			  real* , 
			  std::size_t& , 
			  std::size_t&,
			  Function&, 
			  real);

      ~SurfaceDistribution();

      //Every core read in all surfaces
      void readsurface(Mesh&, 
		       std::vector<MeshValues<double, Vertex, 1>>&, 
		       std::vector<MeshValues<double, Vertex, 1>>&, 
		       double*);


      //The mapping of the new vertices to the 
      void findbyDetectorRobust(Mesh& , 
				BoundaryMesh&, 
				Mesh&, 
				BoundaryMesh& ,
				real,				
				std::vector<std::size_t>::iterator& ,
				real*, 
				real* , 
				real* , 
				real , 
				real , 
				real, 
				real , 
				std::vector<std::size_t>& , 
				MeshFunction<real>& , 
				MeshFunction<real>&, 
				MeshFunction<real>&, 
				std::map<std::size_t,EdgeVertex>&, 
				Function&,
				Function&,
				MeshValues<size_t, dolfin::Vertex, 1>&,
				Function&);
      
      void findSurface(Mesh& , 
		       BoundaryMesh&, 
		       Mesh&, 
		       BoundaryMesh& ,
		       real,				
		       std::vector<std::size_t>::iterator& ,
		       Function&,
		       Function&,
		       MeshFunction<std::size_t>& , //changed
		       real& z_outflow_apex);
      
      //The information of surface meshes attached to vertices are converted to information attached to surface elements
      void preparesurface(MeshFunction<std::size_t>&,
			  MeshFunction<std::size_t>& , 
			  BoundaryMesh& , 
			  Mesh&, 
			  std::map<std::size_t, std::size_t >&,
			  Function&);

      //Define new surface and velocity functions
      void defineSurfaceFunctions(Mesh& , 
				  Mesh& ,
				  std::vector<MeshValues<double, Vertex, 1>* >&  , 
				  std::vector<MeshValues<double, Vertex, 1>* >& ,
				  std::vector<MeshValues<double, Vertex, 1>* >& , 
				  std::vector<MeshValues<double, Vertex, 1>* >&  ,
				  double* ,
				  std::map<std::size_t,EdgeVertex>::iterator& , 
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
		      std::size_t*);
      

  
    private: 
      std::vector<MeshValues<double, Vertex, 1>*> surf_mesh_funcs_old;
      std::vector<MeshValues<double, Vertex, 1>*> velo_mesh_funcs_old;
           
      std::map<std::size_t,EdgeVertex> vertex_tree; //saves vertex as key and vertices on original facet are attached
      std::map<std::size_t,EdgeVertex>::iterator MapIterator;
      std::vector<std::size_t>::iterator Iter;
      
      std::vector<std::size_t> missing;
      std::vector<std::size_t>::iterator itmissing;
      std::map<std::size_t, std::vector<std::size_t> > send_to_owner;
      std::map<std::size_t, std::size_t > receive_surface;
            
      real points[DIM*DIM];
      real diff_vu[DIM], diff_wu[DIM];
      real s, u, s_denominator, s_numerator;

      real surf_points[DIM];
      real velopoints[DIM];
      real diff_vu_velo[DIM],diff_wu_velo[DIM];
 			
    };
  }
}

#endif
