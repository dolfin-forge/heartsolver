from ffc import *

# Reserved variables for forms
(a, L, M) = (None, None, None)

# Reserved variable for element
element = None

d = 3

K1 = VectorElement("Lagrange", "tetrahedron", 1)
K2 = VectorElement("Discontinuous Lagrange", "tetrahedron", 0, d*d)
K4 = FiniteElement("Discontinuous Lagrange", "tetrahedron", 0)

v = TestFunction(K2)
gradu = TrialFunction(K2)
u = Function(K1)

icv = Function(K4)

def tomatrix(q):
    return [ [q[d * i + j] for i in range(d)] for j in range(d) ]

vm = tomatrix(v)

a = (dot(gradu,v))*dx
L = mult(icv, dot(grad(u),vm))*dx

compile([a, L, M, element], "Gradient", {'language': 'dolfin', 'blas': False, 'form_postfix': True, 'precision': '15', 'cpp optimize': False, 'split_implementation': True, 'quadrature_points': False, 'output_dir': '.', 'representation': 'tensor', 'cache_dir': None, 'optimize': False})
