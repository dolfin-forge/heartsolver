#ifndef FORMFACTORY_H
#define FORMFACTORY_H


#include <dolfin.h>

namespace dolfin { namespace unicorn {

void FormFactory(Mesh& mesh,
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
		 Function& f);

 void FormIncinerationPlant(Form* a, 
			    Form* L, 
			    Form* aC, 
			    Form* LC, 
			    Form* aS, 
			    Form* LS, 			    
				Form* MeanP);
 

}}

#endif
