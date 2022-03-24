#ifndef FORMFACTORY_H
#define FORMFACTORY_H


#include <dolfin.h>

namespace dolfin { namespace unicorn {

void FormFactory(Mesh& mesh,
		 Form*& a, Form*& L, 
		 Form*& aC, Form*& LC, 
		 //		 Form*& MD, 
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
		 //Function& f, 
		 //		 Form*& Lres, 
		 Function& volume, 
		 Form*& MeanP, 
		 Function& normal, 
		 Function& alpha,
		// Function& phi, 
		 Function& mu);
		 // Form**& MF,
		 //		 Array<Function*>& aero_f, 
		 //Function& dtu,
		 //Form*& E,
		 //Function& gamma);
 
 void FormIncinerationPlant(Form* a, 
			    Form* L, 
			    Form* aC, 
			    Form* LC, 
			    //    Form* Lres, 
			    Form* MeanP);
 

}}

#endif
