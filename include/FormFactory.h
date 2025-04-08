#ifndef FORMFACTORY_H
#define FORMFACTORY_H


#include <dolfin.h>

namespace dolfin { namespace unicorn {

void FormFactory(Mesh& mesh,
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
		 Function& nu,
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
	 Function& dx
	);
 
 void FormIncinerationPlant(Form* a,
                            Form* L,
                            Form* aC,
                            Form* LC,
                            Form* aS,
                            Form* LS,
                            Form* aGrad,
                            Form* LGrad,
                            Form* MeanP,
						    Form* LSpring);
}}

#endif
