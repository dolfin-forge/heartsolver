// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.

// Added by Mattias Aechtner, 2008
// First added:  2008
// Last change: 2017-06-25
//FormFactory.cpp defines the function spaces via the form files 

#include "FormFactory.h"
#include "NavierStokes3D.h"
#include "NavierStokesPressure3D.h"
//#include "ResidualHeart3D.h"
#include "MeanPressure.h"
//#include "Drag3D.h"
//#include "Drag3D_ds.h"
//#include "Energy.h"
#include <ufc.h>
#include <dolfin/fem/UFC.h>
#include <dolfin/fem/Form.h>

using namespace dolfin;
using namespace dolfin::unicorn;

void dolfin::unicorn::FormFactory(Mesh& mesh,
				  Form*& a, Form*& L,
				  Form*& aC, Form*& LC,
				  //				  Form*& MD, 
				  Function& U,
				  Function& U0,
				  Function& Um,
				  Function& W,
				  Function& Wm,
				  Function& P,
				  Function& nu,
				  Function& d1,
				  Function& d2,
				  Function& d3,
				  Function& rho,
				  Function& kf,
				  Function& f,
				  // Form*& Lres,
				  Function& volume,
				  Form*& MeanP,
				  Function& normal,
				  Function& alpha,
				  Function& enblad) 
				  //				  Form**& MF, 
				  // Array<Function*>& aero_f, 
//				  Function& dtu, 
				  //Form*& E,
//				  Function& gamma)
{
  Function* lmbda = new Function(mesh, 1.0);
  Function* mu = new Function(mesh, 1.0);
  Function* phi = new Function(mesh, 1.0);
  Function* sigma = new Function(mesh, 1.0);
  Function* beta_n = new Function(mesh, 100.0); //normal penalty parameter
  Function* beta_t = new Function(mesh, 0.7); //tangential penalty parameter

  a = new NavierStokes3DBilinearForm(U, Um, W, Wm, nu, d1, d2, *phi, *mu, *lmbda, kf, normal, alpha, enblad, *beta_n, *beta_t);
  L = new NavierStokes3DLinearForm(U, U0, Um, W, Wm, P, nu, d1, d2, *phi, f, *mu, *lmbda, kf, normal, alpha, enblad, *beta_n, *beta_t);
  aC = new NavierStokesPressure3DBilinearForm(d1);
  LC = new NavierStokesPressure3DLinearForm(U,U0,d1,Um, Wm);
  // Lres= new ResidualHeart3DLinearForm(U, U0, Um, W, Wm, P,f,kf);
  MeanP=new MeanPressureFunctional(P);
  //  MD = new Drag3D_dsFunctional(normal,U,P,W, kf,*mu);
  // for(uint i = 0; i < aero_f.size(); i++) {
  //MF[i] = new Drag3DFunctional(*aero_f[i], dtu, U, Um, P, nu, d1, d2, f);
  //}
  //E = new EnergyFunctional(U);
}

void dolfin::unicorn::FormIncinerationPlant(Form* a, 
					    Form* L, 
					    Form* aC, 
					    Form* LC, 
					    //Form* Lres, 
					    Form* MeanP)
					    //			clean	    Form* MD, 
					    //					    Form** MF,
//					    Form* E)
					    
{
  if (a) delete a;
  if (L) delete L;
  if (aC) delete aC;
  if (LC) delete LC;
  //if (Lres) delete Lres;
  if (MeanP) delete MeanP;
  //  if (MD) delete MD;
  //  if(E) delete E;
  
}
