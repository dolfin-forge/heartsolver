#ifndef __ELASTIC_SMOOTHER_H
#define __ELASTIC_SMOOTHER_H

#include <dolfin.h>
#include <cstring>
//#include <unicorn_config.h>
#include <dolfin/mesh/mappings/EquiAffineMapping.h>
#include <dolfin/mesh/utilities/MeshQuality.h>
#include <TimeDependentPDE.h>
#include <Project.h>
//#include <dolfin/fem/UFC.h>
#include <ufc.h>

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
#elif HAVE_F77_BLAS
extern "C" {
  void dgemm_(char *transa, char *transb, int *m, int  *n,  int  *k,
              double  *alpha,  double *a, int *lda, double *b, int *ldb,
	      double *beta, double *c, int *ldc);
}
#endif

#define RM(row,col,nrow) ((row) + ((nrow)*(col)))

namespace dolfin { namespace unicorn
{
//-----------------------------------------------------------------------------

//-----------------------------------------------------------------------------
  class ElasticSmoother
  {
  public:
    
    /// Constructor
    ElasticSmoother(Mesh& mesh);
    ~ElasticSmoother()
    {
    };

    void smooth(MeshValues<bool, Vertex, 1>& smoothed_Cells,
		MeshValues<bool, Vertex, 1>& masked_vertices,
		MeshValues<real, Vertex, 1>& h0,
		Function& f, 
		MeshValues<bool, Vertex, 1>& solid_Cells,
		bool solid = false); 

    void maph0(Mesh& mesh, Mesh& sub, MeshValues<int, Vertex, 1>& Cell_map,
	       MeshValues<real, Vertex, 1>& h0, MeshValues<real, Vertex, 1>& subh0);

    static bool onBoundary(Cell& Cell);
    
    static void worstElement(Mesh& mesh, int& index,
			     MeshFunction<bool>& masked_Cells);
    static void elementNhood(Mesh& mesh, Cell& element,
			     MeshFunction<bool>& elements,
			     int depth);
    static void submesh(Mesh& mesh, Mesh& sub,
			MeshFunction<bool>& smoothed_Cells,
			MeshFunction<int>& old2new_vertex,
			MeshFunction<int>& old2new_Cell);
    
    private:
		Mesh& mesh;
  }
    // Sub domain for Dirichlet boundary condition
    class DirichletBoundary : public SubDomain
    {
    public:
      bool inside(const real* x, bool on_boundary) const
      {
	if(on_boundary)// && x[2] < 1.12031)
	  return true;
	else
	  return false;
      }
    };

    class MySource : public Function
    {
    public:
    MySource(Mesh& mesh) : Function(mesh)
      {
      }
      
      void eval(real* values, const real* x) const
      {
	int d = Cell().dim();

	for(int i = 0; i < d; i++)
	{
	  values[i] = 0.0;
	}
	values[1] = 100.0;
      }
    };
    
    class Density : public Function
    {
    public:
      Density(Mesh& mesh) : Function(mesh)
      {
      }
      
      void eval(real* values, const real* x) const
      {
	values[0] = 1.0;
      }
    };
    

    class ElasticityPDE : public TimeDependentPDE
    {
    public:
      ElasticityPDE(Form* a, Form* L,
		    Form* aS, Form* LS,
		    Mesh& mesh,
		    std::vector <BoundaryCondition*>& bc, real T,
		    Function& U,
		    Function& U0,
		    Function& B,
		    Function& B0,
		    TimeStep_Function& kf,
		    Function& icv,
		    real kk,
		    MeshValues<real, Vertex, 1>& h0, 
		    bool solid) :
      TimeDependentPDE(mesh, bc, T, "ElasticSmoother"),
	aS(aS), LS(LS),
	U(U), B(B), B0(B0), kf(kf), icv(icv),
	hmin(0.0), kk(kk), h0(h0),
	qual(0), num_steps(0), max_steps(dolfin_get("Smoother max time steps")),
	min_steps(0), U0(U0), solid(solid)
      {
	kf.k = &k;
	//sampleperiod = T / 10.0;
	sampleperiod = kk;
	//TODO:
	//B.init(mesh, Bx, *aS, 0);
	//B0.init(mesh, B0x, *aS, 0);
    B.init(*aS, 0);
	B0.init(*aS, 0);
	Btmp.init(B.vector().local_size());

	//icv.init(mesh, iCell_vol, *LS, 3);
	icv.init( *LS, 3);

	

	//     B.init(mesh, Bx, *L, 2);
	//     B0.init(mesh, B0x, *L, 2);
	
	// X is compatible with U
	// X.init(mesh, Xx, *a, 0);
	// //X0x.init(X.vector().size());
	// X0.init(mesh, X0x, *a, 0);

	//TODO:
	X.init( *a, 0);
	X0.init( *a, 0);

	X.sync();
	X0.sync();

	int d = mesh.topology().dim();
	
	vxvalues = new real[d * mesh.numVertices()];
	qual = new MeshQuality(mesh);

	init(*a, *L, 0, 0, 0);
	init(U, U0);
      }

      ~ElasticityPDE()
      {
	delete [] vxvalues;
	delete qual;
      }
      
      void computeX()
      {
	X.vector() = U.vector();
	//	X.vector().copy(U.vector(), 0, 0, X.vector().size());
	X.vector().apply();
	X.sync();
	X.vector() *= k;
	X.vector() += X0x;
	X.vector().apply();
	X.sync();
      }
      
      void ComputeInvCellVolume(Vector& iCell_vol)
      {
	//iCell_vol.init(mesh.numCells());
	
	real* icvarr = new real[iCell_vol.local_size()];
	
	for (CellIterator Cell(mesh()); !Cell.end(); ++Cell) 
	{
	  icvarr[Cell->index()] = 1.0 / (Cell->volume());
	}
	iCell_vol.set(icvarr);
	iCell_vol.apply();

	delete[] icvarr;
      }

      void computeB()
      {
	tic();
	
	//assembler.assemble(BM, *aS);
	//BM.mat().lump(Bm.vec());

	ComputeInvCellVolume(iCell_vol);

	Btmp.zero();
	assembler->assemble(Btmp, *LS);
		
	B.vector() = Btmp;
	B.vector().apply();
	B.sync();
	B.vector() *= k;
	B.vector()+= B0.vector();
	message("computeB took %g seconds",toc());

//  	cout << "B: " << endl;
//  	B.vector().disp();

//  	cout << "B0: " << endl;
//  	B0.vector().disp();

//  	cout << "U: " << endl;
//  	U.vector().disp();

// //  	cout << "U0: " << endl;
// //  	U0.vector().disp();

//  	cout << "icv: " << endl;
//  	icv.vector().disp();

	B.vector().apply();
	B.sync();
      }
      
      void shift()
      {
	//cout << "shift()" << endl;
	U0.vector() = U.vector();
	X0.vector() = X.vector();
	B0.vector() = B.vector();
	// X0.vector().copy(X.vector(), 0, 0,
	//			       X0.vector().size());
	//	B0.vector().copy(B.vector(), 0, 0,
	//			       B0.vector().size());
	X0.vector().apply();
	U0.vector().apply();
	B0.vector().apply();
	B0.sync();
	X0.sync();
	U0.sync();
      }
      
      void preparestep()
      {
	//	MPI::startTimer(timer0);
// 	int d = mesh().topology().dim();
// 	int N = mesh().numVertices();
// 	int M = mesh().numCells();

// 	real* Barr = B.vector().vec().std::vector();

// 	for (CellIterator c(mesh()); !c.end(); ++c)
// 	{
// 	  for(int i = 0; i < d * d; i++)
// 	  {
// 	    real val = initial_B(*c, h0, i);
	    
// 	    Barr[i * M + c->index()] = val;
// 	  }
// 	}

	shift();
      }
      
      void prepareiteration()
      {
	// FIXME: BC doesn't seem to always be satisfied, why not?
// 	set("output destination", "silent");
// 	for (size_t i = 0; i < bc().size(); i++)
// 	  bc()[i]->apply(M, U.vector(), a());
// 	set("output destination", "terminal");
// 	cout << "Uafter: " << endl;
// 	U.vector().vec().disp();

//  	cout << "X0 0: " << endl;
//  	X0.vector().disp();

	computeX();
	computeB();
	deform_x(X);
	/*if(!solid)
	  deform_x(X);
	  else*/ 
	//deform_x(X, smoothed_Cells, solid);

//  	cout << "X0 1: " << endl;
//  	X0.vector().disp();

	qual->meshQuality();
	message(" Mesh quality in ElasticSmoother: %g, t: %g", qual->mu_min, t);
	//cout << "U: " << x->norm(linf) << endl; jeannette

	reassemble = true;
      }
      
      void fu(const Vector& x, Vector& dotx, real T)
	//void fu(const uBlasVector& x, uBlasVector& dotx, real T)
      {
// 	cout << "X: " << endl;
// 	X.vector().vec().disp();
// 	cout << "U: " << endl;
// 	U.vector().vec().disp();
// 	cout << "B: " << endl;
// 	B.vector().vec().disp();
	
	assembler->assemble(dotx, L(), reset_tensor);
	//     for (size_t i = 0; i < bc_mom.size(); i++)
	//       bc_mom[i]->apply(M, dotx, a());
// 	set("output destination", "silent");
// 	assembler.assemble(dotx, L());
// 	for (size_t i = 0; i < bc().size(); i++)
// 	  bc()[i]->apply(M, dotx, a());
// 	set("output destination", "terminal");
	
	//cout << "dtU: " << dotx.norm(linf) << endl;
	
//  	cout << "dtU: " << endl;
//  	dotx.disp();
      }
      
      void save(Function& U, real t)
      {	
	//if(num_steps % 100 == 0)
	//	  solutionfile << U;
	/*
	cout << "Saving at t: " << t << endl;
	//     Function U_0 = U[0];

	//     cout << "U: " << endl;
	//     U.vector().disp();

	if(t == 0.0)
	{
	  solutionfile << U;
	}
	
	if(true)
	  //while(lastsample + sampleperiod < t)
	//if(lastsample + sampleperiod < t)
	{
	  cout << "saved: " << endl;
	  lastsample = std::min(t, lastsample + sampleperiod);
	  solutionfile << U;

	  //MeshQuality qual(mesh());
      
	  qual->meshQuality();
      
	  real vol_min = 1.0e12;
	  real vol_max = 0.0;
      
	  for (CellIterator c(mesh()); !c.end(); ++c)
	  {
	    Cell& Cell = *c;
	
	    vol_min = std::min(vol_min, Cell.volume());
	    vol_max = std::max(vol_max, Cell.volume());
	  }
      
      
	  qual->disp();
	}
	*/
	//qual->disp();
      }

      void u0(GenericVector& x)
      {
	// MPI::startTimer(timer2);
	int d = mesh().topology().dim();
	int N = mesh().numVertices();
	if(MPI::size() > 1)
	  N = mesh().distdata().global_numVertices();
	int M = mesh().numCells();
	if(MPI::size() > 1)
	  M = mesh().distdata().global_numCells();

	{
	  UFC ufc(aS->form(), mesh(), aS->dofmaps());
	  Cell c(mesh(), 0);
	  size_t local_dim = c.numEntities(0);
	  size_t *idx  = new size_t[d * d * local_dim];
	  size_t *id  = new size_t[d * d * local_dim];
	  real *B_block = new real[d * d * local_dim];  

	  for (CellIterator Cell(mesh()); !Cell.end(); ++Cell)
	  {
	    ufc.update(*Cell, mesh().distdata());
	    (aS->dofmaps())[0].tabulate_dofs(idx, ufc.Cell, Cell->index());

	    size_t jj = 0;    
	    for(int ii = 0; ii < d * d; ii++)
	    {
	      real val = initial_B(*Cell, h0, ii, solid);
	      B_block[jj] = val;
	      id[jj++] = idx[ii];
	    }
	    B.vector().set(B_block, jj, id);
	  }
	  
	  B.vector().apply();
	  B.sync();
	  delete[] idx;
	  delete[] id;
	  delete[] B_block;
	}

	{
	  UFC ufc(a().form(), mesh(), a().dofmaps());
	  Cell c(mesh(), 0);
	  size_t local_dim = c.numEntities(0);
	  size_t *idx  = new size_t[d * local_dim];
	  size_t *id  = new size_t[d * local_dim];
	  real *X_block = new real[d * local_dim];  
	  
	  for (CellIterator Cell(mesh()); !Cell.end(); ++Cell)
	  {
	    ufc.update(*Cell, mesh().distdata());
	    (a().dofmaps())[0].tabulate_dofs(idx, ufc.Cell, Cell->index());
	    
	    size_t ii = 0;
	    size_t jj = 0;    
	    for(size_t i = 0; i < d; i++) 
	    {
	      for(VertexIterator v(*Cell); !v.end(); ++v, ii++) 
	      {
		if (!mesh().distdata().is_ghost(v->index(), 0)) 
		{
		  X_block[jj] = v->x()[i];
		  id[jj++] = idx[ii];
		}
		else
		{
		}
	      }
	    }
	    X.vector().set(X_block, jj, id);
	  }
	  X.vector().apply();
	  X.sync();
	  delete[] X_block;
	  delete[] idx;
	  delete[] id;
	}

	U.vector().zero();

	//message("ElasticSmoother timer u0: %g", MPI::stopTimer(timer2));
      }

      void revert()
      {
	B.vector() = B0.vector();
	B.vector().apply();
      }

      //bool update(const uBlasVector& u, real t, bool end)
      bool update(real t, bool end)
      {
	
	message("ElasticSmoother::update:");

	max_steps = dolfin_get("Smoother max time steps");

// 	cout << "U:" << endl;
// 	U.vector().disp();
// 	cout << "B:" << endl;
// 	B.vector().disp();

	//deform(mesh(), k, U);

	qual->meshQuality();
	//qual.disp();
	cout << "smoother_mu_min_: " << qual->mu_min << endl;
	size_t inverted_Cell;
	
	if(qual->isInverted(inverted_Cell)) {
	  cout << "inverted Cell: " << inverted_Cell << endl;
	}

	int d = mesh().topology().dim();
	int N = mesh().numVertices();

	real sstate_tol = 1.0e-9;

	real norm = dotx->norm(linf);
	//	cout << "dotx norm: " << norm << endl; jeannette

	real xnorm = U.vector().norm(linf);


	real hhmin = 1.0e9;

	for(CellIterator ci(mesh()); !ci.end(); ++ci)
	{
	  real h = pow(ci->volume(), 1.0 / ci->dim());
	  real qi = qual->mean_ratio(*ci);

	  hhmin = std::min(hhmin, h);
	}
	hhmin = MeshQuality::reduce_min_scalar(hhmin);


	//	cout << "hhmin: " << hhmin << endl;
	if (xnorm<0.1)
	  k = (1.0/4.0)*hhmin*qual->mu_min;//1.0/4.0
	else
	  k = (1.0/4.0)*hhmin*qual->mu_min/xnorm;//1.0/4.0
	  
        //k = 1.0 / 2.0 * hhmin * qual->mu_min / (xnorm + qual->mu_min);
	message("values %f, %f, %f, %f", hhmin, qual->mu_min, xnorm, k);
        //k = 1.0 / 2.0 * hhmin * qual->mu_min / (xnorm + hhmin);
	//k *= 4.0;
	//k = 0.01;
	//	k = 1.0e-3;
        //k = 1.0e-1;
	//k = 1.0 / 2.0 * hhmin * qual->mu_min / (xnorm + hhmin);
	//k = 1.0 * 1.0 / 2.0 * hhmin * qual->mu_min / (xnorm + 1.0e-7);

	/*Jeannette
	cout << "smoother_incr: " << incr << endl;
	cout << "t: " << t << endl;
	cout << "T: " << T << endl;
	cout << "num_steps: " << num_steps << endl;*/
	
	num_steps++;
	korig = k;


	if(num_steps >= max_steps)
	{
	  return false;
	}
	return true;

      }

      static void deform(Mesh& mesh, real k, Function& u);
      void deform_x(Function& X);

      Form* aS;
      Form* LS;
      Form* aP;
      Form* LP;

      Function& U;
      Function& U0;

      Function& B;
      Function& B0;
      TimeStep_Function& kf;
      Function& icv;
      Function X;
      Function X0;
      Vector B0x, Bx, Btmp;
      Matrix BM;
      Vector Bm;
      Vector X0x, Xx;
      Vector iCell_vol;
      
      Vector xx0, xxtmp;
      
      real* vxvalues;

      real hmin;
      real kk;
      real uhmin0;
      MeshValues<real, Vertex, 1>& h0;

      MeshQuality* qual;

      int num_steps;
      int max_steps;
      int min_steps;
      bool solid; 

//       real timer0;
//       real timer1;
//       real timer2;
    };
  };
//-----------------------------------------------------------------------------
}}

#endif
