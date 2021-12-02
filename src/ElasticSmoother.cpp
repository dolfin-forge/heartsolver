#include <ElasticSmoother.h>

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

void smooth(MeshValues<bool, Vertex, 1>& smoothed_Cells,
    MeshValues<bool, Vertex, 1>& masked_vertices,
    MeshValues<real, Vertex, 1>& h0,
    Function& f, 
    MeshValues<bool, Vertex, 1>& solid_Cells,
    bool solid = false); 

{
  real timer1 = time(); //.restart();
  message("-------------------------------------------------");
  message( "elastic smooth");
  int d = mesh.topology().dim();

  Mesh& sub = mesh;

  MeshValues<int, Vertex, 1> vertex_map;
  MeshValues<int, Vertex, 1> cell_map;

  MeshValues<real, Vertex, 1>& subh0 = h0;

  MeshQuality q(sub);
  q.meshQuality();

  //real E = 0.0001; // Young's modulus, original bei E 1.0
  real E = 1.0; // Young's modulus, original bei E 1.0
  message("Young's modulus is now: %f", E);
  real nu = 0.0; // Poisson's ratio orginalet
  
  message("nu is now: %f", nu);

  real lmbdaval = E * nu / ((1 + nu) * (1 - 2 * nu));
  real muval = E / (2 * (1 + nu));

  real betaval = 1.0 * E; // Damping (sqrt(E))

  real kk = 1.0 / 2.0 * q.h_min * q.mu_min;

  //MySource f(sub);
  Density rho(sub);
  Quality qual(sub, subh0);
  MyBC bcf(sub);
  InitialValue u0(sub, subh0);

  //NodeNormal node_normal(mesh);

  DirichletBoundary dboundary;
  //  SlipBC bc0(sub, dboundary, node_normal);
  DirichletBC bc0(bcf, sub, dboundary);
  MeshBC bc1(sub, dboundary, masked_vertices);
  
  Function lmbda(sub, lmbdaval);
  //Function mu(sub, muval);
  Function mu;
  Function beta(sub, betaval);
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
  
  Array <BoundaryCondition*> bc;
  if(!solid){
    bc.push_back(&bc0);//changed, uncommented for solid part
    bc.push_back(&bc1); 
  }

  
  if(d == 2)
  {
    a = new Elasticity2DBilinearForm(mu, lmbda, beta, qual, kf);
    L = new Elasticity2DLinearForm(U, U0, B, f, mu, lmbda, qual, kf);
    aS = new ElasticityStress2DBilinearForm();
    LS = new ElasticityStress2DLinearForm(B, U, icv);
  }
  else if(d == 3)
  {
    a = new Elasticity3DBilinearForm(mu, lmbda, beta, qual, kf);
    L = new Elasticity3DLinearForm(U, U0, B, f, mu, lmbda, qual, kf);
    aS = new ElasticityStress3DBilinearForm();
    LS = new ElasticityStress3DLinearForm(B, U, icv);
  }
    
  ElasticityPDE pde(a, L, aS, LS, sub, bc, T, U, U0, B, B0, kf, icv,
		    kk, subh0, solid);
  pde.J = J;
  pde.reset_tensor = reset_tensor;
  //Compute solution
  //pde.timer1.restart();
  mu.init(mesh, mux, *a, 2); 
  mu.vector().zero();
  real *mu_block= new real[mesh.numCells()];
  memset(mu_block, 0.0, mesh.numCells()*sizeof(real));
  MeshFunction<bool> mu_cells(mesh, d); 
  for (CellIterator c(mesh); !c.end(); ++c)
    {
      Cell& cell = *c;
      mu_block[cell.index()] = 10000*muval;//10000.0*muval;
      mu_cells.set(cell, false); 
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
    if(f->numEntities(d) == 1)
    {
      return true;
    }
  }
  return false;
}