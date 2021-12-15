#include "LaplacianSmoother.h"
#include "MeshBC.h"
#include "Laplacian2D.h"
#include "Laplacian3D.h"
#include "MyCoefficient.h"
#include <dolfin/fem/NodeNormal.h>
using namespace dolfin::unicorn;
using namespace dolfin;

//-----------------------------------------------------------------------------
LaplacianSmoother::LaplacianSmoother(Mesh& mesh) : mesh(mesh)
{
  //cout << "LaplacianSmoother ctor" << endl;
  storeA = new Matrix;
  storeb = new Vector;
}
//-----------------------------------------------------------------------------
void LaplacianSmoother::maph0(Mesh& mesh, Mesh& sub,
			    MeshValues<int, Cell, 1>& cell_map,
			    MeshValues<real,Cell,1>& h0,
			    MeshValues<real,Cell,1>& subh0)
{
  //subh0(sub, sub.topology().dim()); TODO:

  for (CellIterator c(mesh); !c.end(); ++c)
  {
    Cell& cell = *c;

    //int subid = cell_map(cell);
//     cout << "subid: " << subid << endl;
//     cout << "h0: " << h0.get(cell) << endl;

    if(*cell_map[cell] != -1)
      subh0(cell_map(cell)) = *h0[cell];
  }
}
//-----------------------------------------------------------------------------
void LaplacianSmoother::smooth(MeshValues<bool, Cell, 1>& smoothed_cells,
			        MeshValues<bool, Vertex, 1>& masked_vertices,
			        MeshValues<real, Cell, 1>& h0,
			       Vector* node_values,
			       Vector& motionx,
			       bool reset, Function& viscosity,
			       bool solid)
{
  message("--------------------------------------------------");
  message("laplacian smooth");
  int d = mesh.topology().dim();

  Mesh& sub = mesh;

  MeshValues<int, Vertex, 1> vertex_map(sub, 0);
  MeshValues<int, Cell, 1> cell_map(sub, 0);

  MeshValues<real, Cell, 1> subh0 = h0;
 
  MeshQuality q(sub);
  q.compute();

  MySource f(sub);
  MyBC bcf(sub);

  MyCoefficient my_coefficient;

  DirichletBoundary dboundary;
  DirichletBC bc0(bcf, sub, dboundary);
  NodeNormal node_normal(mesh);
  SlipBC bc2(sub, dboundary, node_normal);
  MeshBC bc1("Dirichlet", sub, dboundary, masked_vertices, node_values);
  
  Form* a = 0;
  Form* L = 0;

  // if(d == 2)
  // {
  //   Laplacian2D::BilinearForm aa(mesh); //TODO: viscosity
  //   Laplacian2D::LinearForm LL(mesh, my_coefficient); //TODO: f
  // }
  // else if(d == 3)
  // {
  //   Laplacian3D::BilinearForm aa(mesh);
  //   Laplacian3D::LinearForm LL(mesh, my_coefficient);
  // }
  
  GenericMatrix& A = *storeA;
  GenericVector& b = *storeb;

  //bool reset = true;

  //Assembler assembler(sub);
  Assembler::assemble(A, *a, reset);
  Assembler::assemble(b, *L, reset);

  Laplacian2D::BilinearForm aa(mesh);
  if(!solid)
    bc0.apply(A, b, aa); //TODO: all apply(A, b, *a)
  if(solid)
    bc2.apply(A, b, aa);
  bc1.apply(A, b, aa);
 
  KrylovSolver ksolver(bicgstab, default_pc);
  //ksolver.set("Krylov monitor convergence", true); //TODO: 
  MPI::startTimer();
  ksolver.solve(A, motionx, b);
  message("LaplacianSmoother timer smooth: %g", MPI::stopTimer());

  delete a;
  delete L ;
}
//-----------------------------------------------------------------------------
bool LaplacianSmoother::onBoundary(Cell& cell)
{
  int d = cell.mesh().topology().dim();

  for (FacetIterator f(cell); !f.end(); ++f)
  {
    if(f->num_entities(d) == 1)
    {
      return true;
    }
  }
  return false;
}
//-----------------------------------------------------------------------------
