from ffc import *

# Reserved variables for forms
(a, L, M) = (None, None, None)

# Reserved variable for element
element = None

K1  = FiniteElement("Discontinuous Lagrange", "tetrahedron",0)

v = TestFunction(K1)
F = TrialFunction(K1) # Force

k = Function(K1) # Spring constant
deltax = Function(K1) # Distance

a = (dot(F,v))*dx
L = mult(k,dot(deltax,v))*dx
compile([a, L, M, element], "/content/drive/MyDrive/Spring", {'language': 'dolfin', 'blas': False, 'form_postfix': True, 'precision': '15', 'cpp optimize': False, 'split_implementation': True, 'quadrature_points': False, 'output_dir': '.', 'representation': 'tensor', 'cache_dir': None, 'optimize': False})
