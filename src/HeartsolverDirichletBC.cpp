#include "HeartsolverDirichletBC.h"

HeartsolverDirichletBC::HeartsolverDirichletBC(Function& g, 
    MeshFunction<size_t>& sub_domains, size_t sub_domain, BCMethod method):
    BoundaryCondition(), g(g), _mesh(sub_domains.mesh()), method(method),
    user_sub_domain(0)
    {
        initFromMeshFunction(sub_domains, sub_domain);
    }