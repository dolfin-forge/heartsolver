//#include "ElasticSmoother.h"
#include "MeshBC.h"
#include "Elasticity2D.h"
#include "ElasticityStress2D.h"
#include "ElasticityJac2D.h"
#include "Elasticity3D.h"
#include "ElasticityStress3D.h"
#include "ElasticityJac3D.h"
#include <dolfin/fem/NodeNormal.h>

using namespace dolfin::unicorn;
using namespace dolfin;

//-----------------------------------------------------------------------------
ElasticSmoother::ElasticSmoother(Mesh& mesh) : mesh(mesh),
					       reset_tensor(true)
{
  //  cout<< "ElasticSmoother ctor" << endl;
  if(!ParameterSystem::parameters.defined("Smoother max time steps"))
    dolfin_add("Smoother max time steps", 100);
  dolfin_set("Krylov maximum iterations", 100000);
  J = new Matrix;

}
//-----------------------------------------------------------------------------
void ElasticSmoother::maph0(Mesh& mesh, Mesh& sub,
			    MeshValues<int, Cell, 1>& cell_map,
			    MeshValues<real,Cell,1>& h0,
			    MeshValues<real,Cell,1>& subh0)
{
  //subh0.init(sub, sub.topology().dim());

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
void ElasticSmoother::smooth(MeshValues<bool, Cell, 1>& smoothed_cells,
			        MeshValues<bool, Vertex, 1>& masked_vertices,
			        MeshValues<real, Cell, 1>& h0,
			     Function& f, 
			     MeshValues<bool, Cell, 1>& solid_cells,
			     //Function& f_bc,
			     //Function& mu,
			     //SubDomain& dboundary,
			     bool solid)
{
  real timer1 = time(); //.restart();
  message("-------------------------------------------------");
  message( "elastic smooth");
  int d = mesh.topology().dim();

  Mesh& sub = mesh;

  MeshValues<int, Vertex, 1> vertex_map(sub, 0);
  MeshValues<int, Cell, 1> cell_map(sub, 0);

  MeshValues<real, Cell, 1> subh0 = h0;

  MeshQuality q(sub);
  q.compute();

  //real E = 0.0001; // Young's modulus, original bei E 1.0
  real E = 1.0; // Young's modulus, original bei E 1.0
  message("Young's modulus is now: %f", E);
  real nu = 0.0; // Poisson's ratio orginalet
  
  message("nu is now: %f", nu);

  real lmbdaval = E * nu / ((1 + nu) * (1 - 2 * nu));
  real muval = E / (2 * (1 + nu));

  real betaval = 1.0 * E; // Damping (sqrt(E))

  real kk = 1.0 / 2.0 * q.h_min * q.mu_min;
  /* Jeannette
  cout << "k0: " << kk << endl;

  cout << "lmbda: " << lmbdaval << endl;
  cout << "mu: " << muval << endl;*/

  //MySource f(sub);
  Density rho(sub);
  Quality qual(sub, subh0);
  MyBC bcf(sub);
  InitialValue u0(sub, subh0);

  //NodeNormal node_normal(mesh);

  DirichletBoundary dboundary;
  //  SlipBC bc0(sub, dboundary, node_normal);
  DirichletBC bc0(bcf, sub, dboundary);
  MeshBC bc1("Dirichlet", sub, dboundary, masked_vertices);
  
  Function lmbda(sub);
  lmbda = lmbdaval;
  //Function mu(sub, muval);
  Function mu(sub);
  Function beta(sub);
  beta = betaval;
  TimeStep_Function kf(sub);

  real T = 1.0e10;

  real ode_tol = 2.0e0;//problem is linear
 
  dolfin_set("ODE method", "dg");
  dolfin_set("ODE order", 0);
  //set("ODE implicit", false);
  dolfin_set("ODE implicit", true);
  dolfin_set("ODE nonlinear solver", "newton");
  dolfin_set("ODE linear solver", "iterative");
  dolfin_set("ODE matrix-free jacobian", false);
  dolfin_set("ODE M matrix constant", false);


  dolfin_set("ODE tolerance", ode_tol);
  dolfin_set("ODE discrete tolerance", ode_tol);
  
  dolfin_set("ODE monitor convergence", true);
  
  dolfin_set("ODE fixed time step", true);
  dolfin_set("ODE initial time step", kk);
  dolfin_set("ODE maximum time step", kk);

  dolfin_set("ODE maximum iterations", 2);
  
  dolfin_set("ODE save solution", false);
  dolfin_set("ODE solution file name", "primal.py");
  dolfin_set("ODE number of samples", 100);

  Function U;
  Function U0;
  Function B;
  Function B0;
  Function icv;

  Form* a = 0;
  Form* L = 0;
  Form* aS = 0;
  Form* LS = 0;
  
  std::vector <BoundaryCondition*> bc;
  if(!solid){
    bc.push_back(&bc0);//changed, uncommented for solid part
    bc.push_back(&bc1); 
  }

  
  if(d == 2)
  {
    a = new Elasticity2D::BilinearForm(sub, mu, lmbda, beta, qual, kf);
    L = new Elasticity2D::LinearForm(sub, U, U0, B, f, mu, lmbda, beta, qual, kf);
    aS = new ElasticityStress2D::BilinearForm(sub);
    LS = new ElasticityStress2D::LinearForm(sub, B, U, icv);
  }
  else if(d == 3)
  {
    a = new Elasticity3D::BilinearForm(sub, mu, lmbda, beta, qual, kf);
    L = new Elasticity3D::LinearForm(sub, U, U0, B, f, mu, lmbda, beta, qual, kf);
    aS = new ElasticityStress3D::BilinearForm(sub);
    LS = new ElasticityStress3D::LinearForm(sub, B, U, icv);
  }
    
  ElasticityPDE pde(a, L, aS, LS, sub, bc, T, U, U0, B, B0, kf, icv,
		    kk, subh0, solid);
  pde.J = J;
  pde.reset_tensor = reset_tensor;
  //Compute solution
  //pde.timer1.restart();
  mu.init(*a, 2); 
  mu.vector().zero();
  real *mu_block= new real[mesh.num_cells()];
  memset(mu_block, 0.0, mesh.num_cells()*sizeof(real));
  MeshValues<bool, Cell, 1> mu_cells(mesh, d); 
  for (CellIterator c(mesh); !c.end(); ++c)
    {
      Cell& cell = *c;
      mu_block[cell.index()] = 10000*muval;//10000.0*muval;
      mu_cells(cell) = false; 
    }

  /*  for (CellIterator c(mesh); !c.end(); ++c)
    {
      Cell& cell = *c;
      
      if(solid_cells.get(cell.index())){
	for (CellIterator ci(cell); !ci.end(); ++ci){
	  if(!solid_cells.get(ci->index())){
	    mu_block[ci->index()] = 100000*muval;
	    mu_cells.set(*ci, true); 
	  }
	}
      }
      }*/
  
  mu.vector().set(mu_block);
  mu.vector().apply();
  //File outfile("smoothed.pvd");
  //outfile<<mu_cells;
  MPI::startTimer();
  pde.solve(U, U0);
  message("ElasticSmoother timer smooth: %g", MPI::stopTimer());
//   File smoothed_mesh("smoothed.xml");
//   smoothed_mesh << sub;

  delete a;
  delete L ;
  delete aS ;
  delete LS ;
  delete[] mu_block; 
  reset_tensor = false;

  if(!reset_tensor)
    J->zero();
  message("ElasticSmoother timer smooth: %g", time() - timer1);
  message("--------------------------------------------------");
}
//-----------------------------------------------------------------------------
bool ElasticSmoother::onBoundary(Cell& cell)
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
void ElasticSmoother::worstElement(Mesh& mesh, int& index,
				   MeshFunction<bool>& masked_cells)
{
  int d = mesh.topology().dim();
  mesh.init(d - 1, d);

  MeshQuality mqual(mesh);

  real mu_min = 1.0e12;
  index = -1;

  for (CellIterator c(mesh); !c.end(); ++c)
  {
    Cell& cell = *c;

    real qual = mqual.mean_ratio(cell);
    if(qual < mu_min && !onBoundary(cell) && !masked_cells(cell))
      //if(qual < mu_min)
    {
      index = cell.index();
      mu_min = qual;
    }
    //mu_min = std::min(mu_min, qual);
  }
}
//-----------------------------------------------------------------------------
void ElasticSmoother::elementNhood(Mesh& mesh, Cell& element,
				   MeshFunction<bool>& elements,
				   int depth)
{
  elements(element) = true;

  if(depth == 0)
    return;

  for (CellIterator c(element); !c.end(); ++c)
  {
    Cell& cell = *c;

    //elements.set(cell, true);
    elementNhood(mesh, cell, elements, depth - 1);
  }
}
//-----------------------------------------------------------------------------
void ElasticSmoother::submesh(Mesh& mesh, Mesh& sub,
                              MeshFunction<bool>& smoothed_cells,
                              MeshFunction<int>& old2new_vertex,
                              MeshFunction<int>& old2new_cell)
{
  
  dolfin_debug("Entering create submesh");

//  old2new_vertex.init(mesh, 0);
//  old2new_cell.init(mesh, mesh.topology().dim());

  int ncells = 0;
  int nvertices = 0;
  
  // Count cells and vertices in submesh
  for (CellIterator c(mesh); !c.end(); ++c)
  {
    Cell& cell = *c;

    if(smoothed_cells(cell) == true)
    {
      ncells++;
    }
  }

  for (VertexIterator n(mesh); !n.end(); ++n)
  {
    Vertex& vertex = *n;

    bool included = false;

    for (CellIterator c(vertex); !c.end(); ++c)
    {
      Cell& cell = *c;
      
      if(smoothed_cells(cell) == true)
      {
	included = true;
      }
    }

    if(included)
    {
      nvertices++;
    }
  }

  
  // Get cell type
  const CellType& cell_type = mesh.type();

  std::size_t current_vertex = 0;
  std::size_t current_cell = 0;

  MeshEditor editor(mesh, cell_type.cellType(), mesh.topology().dim());
  MeshDistributedData distdata(mesh.topology().dim());
//  editor.init(sub, cell_type.cellType(),
//              mesh.topology().dim(), mesh.geometry().dim());

  // Specify number of vertices and cells
  editor.init_vertices(nvertices);
  editor.init_cells(ncells);

  for (VertexIterator n(mesh); !n.end(); ++n)
  {
    Vertex& vertex = *n;

    bool included = false;

    for (CellIterator c(vertex); !c.end(); ++c)
    {
      Cell& cell = *c;
      
      if(smoothed_cells(cell) == true)
      {
	included = true;
      }
    }

    if(included)
    {
      old2new_vertex(vertex.index()) = current_vertex;
      editor.add_vertex(current_vertex, vertex.point());
      distdata.set_map(current_vertex, mesh.distdata().get_global(vertex.index(),0), 0);
      if(mesh.distdata()[DIM].is_ghost(vertex.index()))
      {
	distdata.set_ghost(current_vertex, 0);
	distdata.set_ghost_owner(current_vertex, mesh.distdata().get_owner(vertex),0);
      }

      current_vertex++;
    }
    else
    {
      old2new_vertex(vertex.index()) = -1;
    }
  }

  std::vector<std::size_t> cell_vertices(cell_type.num_entities(0));
  for (CellIterator c(mesh); !c.end(); ++c)
  {
    Cell& cell = *c;

    if(smoothed_cells(cell) == true)
    {
      int cv_idx = 0;
      for (VertexIterator n(cell); !n.end(); ++n)
      {
	int id = old2new_vertex(n->index());
	if(id == -1)
	{
	  cout << "broken: " << n->index() << std::endl;
	}
	cell_vertices[cv_idx++] = id;
      }

      old2new_cell(cell.index()) = current_cell;
      distdata.set_map(current_cell, mesh.distdata().get_cell_global(cell.index()), 3);
      editor.add_cell(current_cell++, cell_vertices);    

    }
    else
    {
      old2new_cell(cell.index()) -1;
    }
  }


  editor.close();
  sub.distdata() = distdata;
  sub.distdata().invalid_numbering();
  sub.renumber();

  dolfin_debug("submesh created"); 
  //  File submesh("submesh.pvd");
  //  submesh << sub;
  
  ///  File submeshfile("submesh.xml");
  //  submeshfile << sub;
}
//-----------------------------------------------------------------------------
void ElasticSmoother::ElasticityPDE::deform(Mesh& mesh, real k, Function& W)
{
  /* Jeannette
  cout << "deform: " << endl;

  cout << "k: " << k << endl;*/

  MeshGeometry& geometry = mesh.geometry();
  
  int N = mesh.num_vertices();
  
  real* Warr = new real[W.vector().local_size()];
  W.vector().get(Warr);

  // Update the mesh
  for(VertexIterator n(mesh); !n.end(); ++n)
  {
    Vertex& vertex = *n;
    
    for(std::size_t i = 0; i < mesh.topology().dim(); i++)
    {
      geometry.x(vertex.index(), i) += k * (Warr[i * N + vertex.index()]);
    }
  }

  delete[] Warr;
}
//-----------------------------------------------------------------------------
void ElasticSmoother::ElasticityPDE::deform_x(Function& X)
{
  MeshGeometry& geometry = mesh().geometry();
  
  size_t d = mesh().topology().dim();
  size_t N = mesh().num_vertices();
  if(MPI::size() > 1)
    N = mesh().distdata().num_global_vertices();
  
  UFC ufc(a().form(), mesh(), a().dofmaps());
  Cell c(mesh(), 0);
  std::size_t local_dim = c.num_entities(0);
  std::size_t *idx  = new std::size_t[d * local_dim];
  std::size_t *id  = new std::size_t[d * local_dim];
  real *X_block = new real[d * local_dim];  
  
  // Update the mesh
  for (CellIterator cell(mesh()); !cell.end(); ++cell)
  {
    ufc.update(*cell, mesh().distdata());
    (a().dofmaps())[0].tabulate_dofs(idx, ufc.cell, cell->index());

    X.vector().get(X_block, d * local_dim, idx);

    std::size_t j = 0;
    for(VertexIterator v(*cell); !v.end(); ++v)
    {
      Vertex& vertex = *v;

      if (true || !mesh().distdata()[DIM].is_ghost(v->index())) 
      {
	for(std::size_t i = 0; i < d; i++)
	{
	  geometry.x(vertex.index(), i) = X_block[i * local_dim + j];
	}
      }
      j++;
    }
  }

  delete[] X_block;
  delete[] idx;
  delete[] id;

  MPI_Barrier(dolfin::MPI::DOLFIN_COMM);
}
//-----------------------------------------------------------------------------





