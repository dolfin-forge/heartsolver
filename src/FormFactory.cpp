// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.

// Added by Mattias Aechtner, 2008
// First added:  2008
// Last change: 2017-06-25
//FormFactory.cpp defines the function spaces via the form files 

#include "FormFactory.h"
#include "NavierStokes3D.h"
#include "NSEMomentum3D.h"
#include "NavierStokesStress3D.h"
#include "NavierStokesPressure3D.h"
#include "NSEContinuity3D.h"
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
				  Function& alpha) 
				  //				  Form**& MF, 
				  // Array<Function*>& aero_f, 
//				  Function& dtu, 
				  //Form*& E,
//				  Function& gamma)
{
  Function* lmbda = new Function(mesh, 0.0); // TODO: This is 0 in heart-valves, why?
  Function* mu = new Function(mesh, 1.0); // TODO: This needs to be given as an argument
  Function* phi = new Function(mesh, 1.0); // TODO: This too
  Function* bf = new Function(mesh, 0.0); //nu_s solid damping says Carme, so why 0?

  Function* vol_inv = new Function(mesh, 1.0); // TODO: This needs to be given as an argument
  Function* Uc = new Function(mesh, 1.0);
  Function* S = new Function(mesh, 1.0);
  Form* aS;
  Form* LS;

  Function* gamma = new Function(mesh, 1.0);

//  a = new NavierStokes3DBilinearForm(Um, Wm, nu, d1, d2, *phi, *mu, *lmbda, kf, nu, alpha);
//  L = new NavierStokes3DLinearForm(U, U, U, U, U, U, U, U, U, U, U, U, U, U, U, U);
//  aC = new NavierStokesPressure3DBilinearForm(d1);
//  LC = new NavierStokesPressure3DLinearForm(U,U0,d1,Um, Wm);

  a = new NSEMomentum3DBilinearForm(*Uc, Um, d1, d2, kf, rho, *phi, *mu, *lmbda, W, Wm, *bf); // bioheart
  L = new NSEMomentum3DLinearForm(U, U, U, U, U, U, U, U, U, U, U, U, U, U, U, U, U);         // bioheart
//  a = new NSEMomentum3DBilinearForm(*Uc, Um, nu, d1, d2, kf, rho, *phi, *mu, *lmbda, W, Wm, *bf, normal, alpha, *gamma);
//  L = new NSEMomentum3DLinearForm(U, U0, *Uc, Um, P, nu, d1, d2, f, kf, rho, *phi, *S, *mu, *lmbda, W, Wm, *bf, normal, alpha, *gamma);
  aC = new NSEContinuity3DBilinearForm(d1, kf);
  LC = new NSEContinuity3DLinearForm(U, kf);
  aS = new NavierStokesStress3DBilinearForm;
  LS = new NavierStokesStress3DLinearForm(*S, U, *mu, *vol_inv);
  MeanP=new MeanPressureFunctional(P);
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
