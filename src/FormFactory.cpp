// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.

// Added by Mattias Aechtner, 2008
// First added:  2008
// Last change: 2017-06-25
//FormFactory.cpp defines the function spaces via the form files 

#include "FormFactory.h"
#include "NavierStokes3D.h"
#include "NavierStokesPressure3D.h"
#include "NavierStokesStress3D.h"
#include "MeanPressure.h"
#include "Spring.h"
#include "Gradient.h"
#include <ufc.h>
#include <dolfin/fem/UFC.h>
#include <dolfin/fem/Form.h>

using namespace dolfin;
using namespace dolfin::unicorn;

void dolfin::unicorn::FormFactory(Mesh& mesh,
				  Form*& a, Form*& L,
				  Form*& aC, Form*& LC,
                                  Form*& aS, Form*& LS,
                                  Form*& aGrad, Form*& LGrad,
				  Function& U,
				  Function& U0,
				  Function& Um,
				  Function& W,
				  Function& Wm,
				  Function& P,
				  Function& mu,
				  Function& d1,
				  Function& d2,
				  Function& d3,
				  Function& rho,
                                  Function& K_inv,
                                  Function& phi_solid,
                                  Function& phi_porous,
				  Function& kf,
				  Function& f,
				  Form*& MeanP,
				  Function& normal,
				  Function& alpha,
                                  Function& S,
                                  Function& vol_inv,
                                  Form*& LSpring,
                                  Function& kSpringf,
                                  Function& fs)
{
  Function* lmbda = new Function(mesh, 1.0);
  Function* normal_dummy = new Function(mesh, 0.0);
//  Function* mu = new Function(mesh, 1.0);
//  Function* phi = new Function(mesh, 1.0);

  a = new NavierStokes3DBilinearForm(Um, Wm, d1, d2, rho, phi_solid, mu, *lmbda, kf, *normal_dummy, alpha, phi_porous, K_inv);
  L = new NavierStokes3DLinearForm(U, U0, Um, W, Wm, P, d1, d2, rho, phi_solid, S, f,fs, mu, *lmbda, kf, *normal_dummy, alpha, phi_porous, K_inv);
  aC = new NavierStokesPressure3DBilinearForm(d1);
  LC = new NavierStokesPressure3DLinearForm(U,U0,d1,Um, Wm);
  aS = new NavierStokesStress3DBilinearForm;
  LS = new NavierStokesStress3DLinearForm(S, U, mu, vol_inv);
  MeanP=new MeanPressureFunctional(P);
  aGrad = new GradientBilinearForm;
  LGrad = new GradientLinearForm(U, vol_inv);
  LSpring = new SpringLinearForm(kSpringf,fs);
}

void dolfin::unicorn::FormIncinerationPlant(Form* a,
                                            Form* L,
                                            Form* aC,
                                            Form* LC,
                                            Form* aS,
                                            Form* LS,
                                            Form* aGrad,
                                            Form* LGrad,
                                            Form* MeanP,
                                            Form* LSpring)
{
  if (a) delete a;
  if (L) delete L;
  if (aC) delete aC;
  if (LC) delete LC;
  if (aS) delete aS;
  if (LS) delete LS;
  if (aGrad) delete aGrad;
  if (LGrad) delete LGrad;
  if (MeanP) delete MeanP;
  if (LSpring) delete LSpring;
}
