#ifndef __LAPLACIAN_SMOOTHER_H
#define __LAPLACIAN_SMOOTHER_H

#include <dolfin.h>
#include <cstring>
#include <unicorn_config.h>
//#include <dolfin/mesh/mappings/EquiAffineMapping.h>
//#include <dolfin/mesh/utilities/MeshQuality.h>
#include <TimeDependentPDE.h>
#include <Project.h>


#if HAVE_SUNPERF_H
#include <sunperf.h>
#elif HAVE_SCSL_CBLAS_H
#include <cmplrs/cblas.h>
#elif HAVE_GSL_CBLAS_H
extern "C" {
#include <gsl_cblas.h>
}
#elif HAVE_CBLAS_H
extern "C" {
#include <cblas.h>
}
#endif

#define RM(row,col,nrow) ((row) + ((nrow)*(col)))

namespace dolfin { namespace unicorn
{
//-----------------------------------------------------------------------------
  class LaplacianSmoother
  {
  public:
    
    /// Constructor
    LaplacianSmoother(Mesh& mesh);
    ~LaplacianSmoother()
    {
      delete storeA;
      delete storeb;

    };

    void smooth(MeshValues<bool, Cell, 1>& smoothed_cells,
			        MeshValues<bool, Vertex, 1>& masked_vertices,
			        MeshValues<real, Cell, 1>& h0,
			       Vector* node_values,
			       Vector& motionx,
			       bool reset, Function& viscosity,
			       bool solid=false);

    void maph0(Mesh& mesh, Mesh& sub,  MeshValues<int, Cell, 1>& cell_map,
	        MeshValues<real, Cell, 1>& h0,  MeshValues<real, Cell, 1>& subh0);

    static bool onBoundary(Cell& cell);
    
    static void worstElement(Mesh& mesh, int& index,
			     MeshFunction<bool>& masked_cells);
    static void elementNhood(Mesh& mesh, Cell& element,
			     MeshFunction<bool>& elements,
			     int depth);
    static void submesh(Mesh& mesh, Mesh& sub,
			MeshFunction<bool>& smoothed_cells,
			MeshFunction<int>& old2new_vertex,
			MeshFunction<int>& old2new_cell);
    
    Mesh& mesh;
    Matrix* storeA;
    Vector* storeb;
    //Assembler* assembler;
    
    // Sub domain for Dirichlet boundary condition
    class DirichletBoundary : public SubDomain
    {
    public:
      bool inside(const real* x, bool on_boundary) const
      {
	if(on_boundary)
	  return true;
	else
	  return false;
      }
    };

    class MySource : public Function
    {
    public:
    MySource(Mesh& mesh) : Function(mesh), mesh(mesh)
      {
      }
    Mesh mesh;
    void eval(real* values, const real* x) const
      {
        int d = mesh.type().dim();

        for(int i = 0; i < d; i++)
        {
          values[i] = 0.0;
        }
      }
    };
    
    class MyBC : public Function
    {
    public:
    MyBC(Mesh& mesh) :
      Function(mesh)
      {
      }
      
      void eval(real* values, const real* x) const
      {
	int d = mesh().topology().dim();
	
	for(int i = 0; i < d; i++)
	{
	  values[i] = 0.0;
	}
      }
    };

  };
//-----------------------------------------------------------------------------
}}

#endif
