#include <dolfin>

#ifndef __HEARTSOLVER_DIRICHLET_BC_H
#define __HEARTSOLVER_DIRICHLET_BC_H


namespace dolfin {
    class HeartsolverDirichletBC : public DirichletBC
    {
        public:
            HeartsolverDirichletBC(Function& g, MeshFunction<size_t>& sub_domains, size_t sub_domain, BCMethod method = topological);
        private:
    }
}