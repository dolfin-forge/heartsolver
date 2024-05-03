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
extern "C" {
  void dgesv_(int *N, int *NRHS, double *A, int *LDA, int *IPIV, double *B, int *LDB, int* INFO );
}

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
                          Mesh& mesh_original, 
			  std::vector<MeshFunction<double>*>& ,
			  std::vector<MeshFunction<double>*>& ,
			  MeshFunction<dolfin::uint>& ,
			  MeshFunction<dolfin::uint>& ,
			  dolfin::uint&,
			  dolfin::uint&,
			  Function& boolbc,
                          Function& boolbc_original,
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

      // Mapping of vertices on the coarse Initial Surface Mesh to vertices
      // on the surface of the Volume Mesh. These are the vertices that will be
      // moved in accordance with the frame.xml files. Other vertices on the
      // surface will be moved by interpolating the movement. Internal vertices
      // will be moved by mesh smoothing.
      void findbyDetectorRobust(Mesh& mesh_org, // Initial (coarse) Surface Mesh. Used for deformation of the heart wall
                               Mesh& mesh, // Volume mesh
                               real gmarg, // A manual detection cube around each vertex is used, for some reason.
					   // Vertices within this cube are considered to have matching positions.
					   // IntersectionDetector should be able to do this automatically instead.
					   // gmarg is the size of the detection cube.
                               std::vector<dolfin::uint>::iterator& Iter, // Iterates through cells in the coarse mesh
									  // that overlap a given vertex on the
									  // boundary of the volume mesh. This is a
									  // member variable, shouldn't be an argument.
									  // Safe to remove.
                               real* point, 
                               real* diff_vu, 
                               real* diff_wu, 
                               real s, 
                               real u, 
                               MeshFunction<real>& vertex_s, 
                               MeshFunction<real>& vertex_u, 
                               MeshFunction<real>& vertex_l, 
                               std::map<dolfin::uint,EdgeVertex>& vertex_tree, 
                               Function& boolbc_original,
                               Function& testsurface,
                               Function& backup);

      // Labling of vertices on the boundary of the Volume Mesh as Wall, Inflow
      // Boundary or Outflow Boundary, as given by sub_domains_nodes_Org. The
      // result is stored in testsurface. 
      void findSurface(Mesh& mesh_org, // Refined Surface Mesh
                      Mesh& mesh, // Volume mesh
                      real gmarg, // A manual detection cube around each vertex is used, for some reason. Vertices
				  // within this cube are considered to have matching positions. IntersectionDetector
				  // should be able to do this automatically instead. gmarg is the size of the detection cube.
                      std::vector<dolfin::uint>::iterator& Iter, // Iterates through cells in the Refined Surface Mesh
								 // that overlap a given vertex on the boundary of the
								 // volume mesh. This is a member variable, shouldn't
								 // be an argument. Safe to remove.
                      Function& boolbc, // True for all vertices in the Volume mesh that are on the boundary, otherwise false
                      Function& testsurface, // [out] Stores the result, i.e. marks what vertices are on the inflow and
					     // outflow part of the boundary. Linked to the Volume Mesh.
                      MeshFunction<dolfin::uint>& sub_domains_nodes_Org); // MeshFunction linked to RefinedSurfaceMesh,
									  // labling vertices as wall, inflow or
									  // outflow. This was set from the label.xml
									  // file, and the same information is put into
									  // testsurface
      
      //The information of surface meshes attached to vertices are converted to information attached to surface elements
      void preparesurface(MeshFunction<dolfin::uint>&,
			  BoundaryMesh& , 
			  Mesh&, 
			  Function&);

      //Define new surface and velocity functions
      // What does that even mean? What functions? What do they do?
      void defineSurfaceFunctions(Mesh& mesh, // Volume mesh
                                  Mesh& mesh_org, // Initial (coarse) Surface Mesh
                                  std::vector<MeshFunction<double>*>& surf_mesh_funcs, // Has to do with displacement of the surface, from frame files
                                  std::vector<MeshFunction<double>*>& velo_mesh_funcs, // Velocity of displacement of the surface
                                  std::vector<MeshFunction<double>*>& surf_mesh_funcs_old,
                                  std::vector<MeshFunction<double>*>& velo_mesh_funcs_old,
				  std::map<dolfin::uint,EdgeVertex>::iterator& MapIterator, 
				  real* surf_points,
				  real* velopoints,
				  real* diff_vu,
				  real* diff_wu,
				  real* diff_vu_velo,
				  real* diff_wu_velo,
				  real s,
				  real u,
				  MeshFunction<real>& vertex_s,
				  MeshFunction<real>& vertex_u,
				  MeshFunction<real>& vertex_l,
				  Function& boolbc);
      
      //Marking all vertices on boundary with one
      void BoundaryBC(Form& fform,
		      Mesh& mesh, 
		      Function& markbc);
      

  
    private:
      void markDeformingBoundary(Mesh& mesh,  // Full volume mesh
                                 Mesh& mesh_org,  // Old RefinedSurfaceMesh
                                 Function& boolbc_original);  // True for original surface vertices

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
