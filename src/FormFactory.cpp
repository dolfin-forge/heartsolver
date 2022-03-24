// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.

// Added by Mattias Aechtner, 2008
// First added:  2008
// Last change: 2017-06-25
//FormFactory.cpp defines the function spaces via the form files 

#include "FormFactory.h"
//#include "NavierStokes3D.h"
#include "NavierStokesPressure3D.h"
#include "NSEMomentum3D.h"
#include "NavierStokesStress3D.h"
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
				  Form*& aS, Form*& LS,
				  Form*& MeanP,
				  Function& U,
				  Function& U0,
				  Function& Uc,
				  Function& Um,
				  Function& W,
				  Function& Wm,
				  Function& P,
				  Function& d1,
				  Function& d2,
				  Function& rho,
				  Function& kf,
				  Function& phi,
				  Function& mu,
				  Function& vol_inv,
				  Function& S,
				  Function& f) 
{
  Function* lmbda = new Function(mesh, 1.0);
  Function* bf = new Function(mesh, 0.0); //nu_s solid damping
  //Function* f = new Function(mesh, 0.0); //external force


  a = new NSEMomentum3DBilinearForm(Uc, Um, d1, d2, kf,
				     rho, phi, mu, *lmbda, W, Wm, *bf);

  L = new NSEMomentum3DLinearForm(U, U0, Uc, Um, P, 
				   d2, d2, f, kf,
				   rho, phi, S, mu, *lmbda, W, Wm, *bf);

  aS = new NavierStokesStress3DBilinearForm;
  LS = new NavierStokesStress3DLinearForm(S, U, mu, vol_inv);

  aC = new NavierStokesPressure3DBilinearForm(d1);
  LC = new NavierStokesPressure3DLinearForm(U,U0,d1,Um, Wm);
  MeanP =new MeanPressureFunctional(P);

}

void dolfin::unicorn::FormIncinerationPlant(Form* a, 
		    Form* L, 
			    Form* aC, 
			    Form* LC, 
			    Form* aS, 
			    Form* LS, 			    
				Form* MeanP){

  if (a) delete a;
  if (L) delete L;
  if (aC) delete aC;
  if (LC) delete LC;
  if (aS) delete aS;
  if (LS) delete LS;

  if (MeanP) delete MeanP;

  
}
