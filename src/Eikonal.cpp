// First added:  2013-05-27
// Last changed: 2013-05-30
// Calculating the eikonal equation with stability
//
#include "../include/init.h"
#include <dolfin/mesh/BoundaryMesh.h>
#include <dolfin/pde/NonlinearPDE.h>
#include "../include/eikon.h"
#include "../include/Eikonal.h"
#include <dolfin.h>
using namespace dolfin;
using namespace dolfin::unicorn;

Eikonal::Eikonal(Mesh& mesh, MeshFunction<dolfin::uint>& leaflet_facets):J(0), ksolver(0), assembler(0), bc(0), f(0), bcf(0),indices(0),sub_domains_facets(0), a(0), L(0), file("distance.pvd")
{
  //Defining the different functions for the eikonal equation and boundary condition
  Function fc(mesh, 1.0);
  f = new Function(mesh, 1.0);
  bcf = new Function(mesh, 0.0);
  if(!a)
    a = new eikonBilinearForm(U0, d1);
  if(!L)
    L = new eikonLinearForm(U0,*f);//d1 is elimnated

  U.init(mesh, x, *a, 0);
  U.sync_ghosts();
  U0.init(mesh, x0, *a, 0);
  U0.sync_ghosts();
  U.vector().zero();
  U0.vector().zero();

  static const dolfin::uint  BOUNDARY=1;
  d1.init(mesh, d1x, *a, 3);
  real *d1_block = new real[mesh.numCells()];
  uint *rows = new uint[mesh.numCells()];
  uint ci = 0;
  for (CellIterator cell(mesh); !cell.end(); ++cell)
    {
      real h = (*cell).diameter();
      uint cid = 0;
      if ( MPI::numProcesses() > 1) 
	cid = mesh.distdata().get_cell_global((*cell).index());
      else 
	cid = (*cell).index();
      d1_block[ci] = 100.0*h;//for finer mesh delta had to be increased in the beginning to get a better initial guess for the Newton method
      rows[ci++] = cid;
    }
  d1x.set(d1_block, mesh.numCells(), rows);
  d1x.apply();
  //Defining the boundary condition
  sub_domains_facets = new MeshFunction<dolfin::uint> (mesh, mesh.topology().dim()-1);


  
  for (CellIterator c(mesh); !c.end(); ++c) {
      for (FacetIterator f(*c); !f.end(); ++f) {
	if(leaflet_facets.get(*f)){
	  sub_domains_facets->set(*f,BOUNDARY);
	  //	  cell_subdomains_marker.set(*c, 1.0);
	}
      }
  }


  //J= 0;

  reset_tensor = true;
  bc = new DirichletBC(*bcf, *sub_domains_facets, BOUNDARY);
  if(!ksolver)
    ksolver = new KrylovSolver(bicgstab, bjacobi);//amg, gmres
  //std::cout<<"finalize eikonal"<<std::endl;
}


//-----------------------------------------------------------------------------
//To modify delta, the stabilization parameter
void Eikonal::computeStabilization(Mesh& mesh,  Vector& d1vector) 
{

 real normw; 
 real *d1_block = new real[mesh.numCells()];
 Cell c(mesh, 0);
 real local_dim = c.numEntities(0);
 real nsd = mesh.topology().dim(); 
 uint ci = 0;
 real C2 = 10.0;
 if(!J)
   C2 = 100.0;
 uint* rows= new uint[mesh.numCells()];
 uint gi = 0;
 uint number=1.0;
 real value = 0.0;
 for (CellIterator cell(mesh); !cell.end(); ++cell)
    {
      real h = (*cell).diameter();
      uint cid = 0;
      if ( MPI::numProcesses() > 1) 
	cid = mesh.distdata().get_cell_global((*cell).index());
      else 
	cid = (*cell).index();
      d1_block[ci] = C2*h;
      rows[ci++] = cid; 
    }
 d1vector.set(d1_block, mesh.numCells(), rows);
 d1vector.apply();
 delete[] d1_block;
 delete[] rows;
}
//-----------------------------------------------------------------------------
//To set the parameters for the solver
void  Eikonal::setParameters(){
  //dolfin_set("ODE maximum iterations", 300);
  //dolfin_set("Krylov relative tolerance", 1e-9);//-9
  //dolfin_set("Krylov absolute tolerance", 1e-20);//-20
  dolfin_set("ODE discrete tolerance", 1.0e-12);
}
//-----------------------------------------------------------------------------
// To shift from one Newton iteration to the next
void Eikonal::shift(Function& U, Function& U0)
{
  U0.vector()=U.vector();
  U0.sync_ghosts();
 
}
//-----------------------------------------------------------------------------
/*void  Eikonal::init(Mesh& mesh, MeshFunction<bool>& solid_cells, Point& midpoint, bool& right){
   //Defining the different functions for the eikonal equation and boundary condition
  Function fc(mesh, 1.0);
  f = new Function(mesh, 1.0);
  bcf = new Function(mesh, 0.0);
  // d1 = new Function;
  a = new eikonBilinearForm(U0, d1);
  L = new eikonLinearForm(U0,*f);//d1 is elimnated

  U.init(mesh, x, *a, 0);
  U.sync_ghosts();
  U0.init(mesh, x0, *a, 0);
  U0.sync_ghosts();
  U.vector().zero();
  U0.vector().zero();
 
  d1.init(mesh, d1x, *a, 3);
  real *d1_block = new real[mesh.numCells()];
  uint *rows = new uint[mesh.numCells()];
  uint ci = 0;
  for (CellIterator cell(mesh); !cell.end(); ++cell)
    {
      real h = (*cell).diameter();
      uint cid = 0;
      if ( MPI::numProcesses() > 1) 
	cid = mesh.distdata().get_cell_global((*cell).index());
      else 
	cid = (*cell).index();
      d1_block[ci] = 10*h;//for finer mesh delta had to be increased in the beginning to get a better initial guess for the Newton method
      rows[ci++] = cid;
    }
  d1x.set(d1_block, mesh.numCells(), rows);
  d1x.apply();
  //Defining the boundary condition
  sub_domains_facets = new MeshFunction<dolfin::uint> (mesh, mesh.topology().dim()-1);
 
  MeshFunction<dolfin::uint> cell_subdomains_marker(mesh);
  cell_subdomains_marker.init(mesh.topology().dim());
  cell_subdomains_marker = 1000.0;
  BoundaryMesh bmesh(mesh);
  static const dolfin::uint  BOUNDARY=1;
  MeshFunction<dolfin::uint>* cell_map = bmesh.data().meshFunction("cell map");
  
  if(bmesh.numCells()){
    for (CellIterator facet(bmesh); !facet.end(); ++facet) {
      sub_domains_facets->set(cell_map->get(facet->index()),BOUNDARY);
      Facet fc(mesh, cell_map->get(facet->index()));
      Cell cc(mesh, fc.entities(mesh.topology().dim())[0]);
      cell_subdomains_marker.set(cc.index(),1);
      
    }
  }
  for (CellIterator c(mesh); !c.end(); ++c)
  {
    Cell& cell = *c;
    Point mp = cell.midpoint();
    
    if(solid_cells.get(cell)){
      for (FacetIterator f(cell); !f.end(); ++f){
	for (int i = 0; i < 2; ++i) {
	  Cell cc(mesh, f->entities(mesh.topology().dim())[i]);
	  if(!solid_cells.get(cc)){
	    real diff = mp[0]-midpoint[0];
	    if(right){
	      if(diff<0.0){
		sub_domains_facets->set(*f,BOUNDARY);
		cell_subdomains_marker.set(cell.index(),1);
	      }
	      }
	      else{
	      if(diff>0.0){
		sub_domains_facets->set(*f,BOUNDARY);
		cell_subdomains_marker.set(cell.index(),1);
		}
	    }
	  }
	}
      }
    }
  }
  
  
  //sub_domains_facets = sub_domains_facets_init;

  File test_file("subdomains_changed.pvd");
  //test_file<<cell_subdomains_marker;
  //J= 0;

  bool reset_tensor = true;
  
  bc = new DirichletBC(*bcf, *sub_domains_facets, BOUNDARY);
  assembler = new Assembler(mesh);
  ksolver = new KrylovSolver(gmres, bjacobi);//amg, gmres
  
  }*/
//-----------------------------------------------------------------------------

void Eikonal::calculate_distance(Mesh& mesh, Function& U_out){
  if(dolfin::MPI::processNumber() == 0)
    dolfin_set("output destination", "terminal");
  else
    dolfin_set("output destination", "silent");

  const real tol = 1.0e-5; //dolfin_get("ODE discrete tolerance");
   message("--------------------------------------------------");
   message("---Starting the Newton Fixpoint Iteration --------");
   message("--------------------------------------------------");
   real res0 = 0;
  
   int maxit = 50;//dolfin_get("ODE maximum iterations");
   real incr;

   //setParameters();
  
   if(!assembler){
     delete assembler;
     assembler = new Assembler(mesh);
     message("new Assembler");
   }
   
   for(int it = 0; it < maxit; it++)
     {
       incr = 0.0;
       if(!J){
	 J=new Matrix;
	 message("new Matrix");
       }
       shift(U, U0);
       assembler->assemble(*J, *a, reset_tensor); 
       /*std::cout<<"finalize jeanentte"<<std::endl;
       dolfin_finalize(); 
       exit(1); */

       assembler->assemble(dotx, *L, reset_tensor);
       
       dolfin_assert(&bc);

       bc->apply(*J, dotx, *a);
       /*std::cout<<"finalize jeanentte"<<std::endl;
       dolfin_finalize(); 
       exit(1);*/
       if(reset_tensor)
	 reset_tensor = false;
       
       dx = x;
       dx.apply();
       ksolver->solve(*J, x, dotx);
       dx -= x;
       dx.apply();
       incr = dx.norm(l2) / x.norm(l2);
       U.sync_ghosts();
       //Euclidean norm of the vector
       //J->mult(x, dx);
       //       dx -= dotx;
       //incr = dx.norm(l2) / dotx.norm(l2);

       if(incr < tol)
	 {
	   message("increment: iteration converged, Norm of the residual vector %g, Norm of vector U %g", dx.norm(l2), U.vector().norm(l2));
	   message("--------------------------------------------------");
	   message("--------------------------------------------------");
	   break;
	 }
       else if(it == maxit - 1)
	 {
	   message("Eikonal: fixed-point iteration didn't converge");
	 }
       else
	 {
	   message("continue iter: Norm of the residual vector %g, Norm of vector U %g", dx.norm(l2), U.vector().norm(l2));
	 }
       message("--------------------------------------------------");

       computeStabilization(mesh, d1x);
       //U.sync_ghosts();
     }
   //  message("efter distance");
   //U.vector().disp();
  
   U.sync_ghosts();
   U_out.vector() = U.vector();
   
   U_out.sync_ghosts();
   // file<<U;
     /*if(bc)
     delete bc;
   if(assembler)
     delete assembler;
   if(ksolver)
     delete ksolver;
   
   
     delete J;*/
   
}
//-----------------------------------------------------------------------------

real Eikonal::calculate_point(Point& p){
  real values[1];
  real position[3] = {p[0], p[1], p[2]};
  U.eval(&values[0], &position[0]);
  // message("value: %g\n", values[0]);

  return values[0];
}
//-----------------------------------------------------------------------------
Eikonal::~Eikonal()
{
  if(bc)
    delete bc;
  if(assembler)
    delete assembler;
  if(ksolver)
    delete ksolver;

  // delete dotx;
   delete J;
   // delete x;
   // delete dx;
}
