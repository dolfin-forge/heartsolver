from ffc import *

# Reserved variables for forms
(a, L, M) = (None, None, None)

# Reserved variable for element
element = None

# Copyright (c) 2005 Johan Jansson (johanjan@math.chalmers.se)
# Licensed under the GNU GPL Version 2
#
# First added:  2005
# Last changed: 2012-05-10
#
# Used to define dof maps for the scalar function defining the boundary (1 if on boundary, otherwise 0)
# Compile this form with FFC: ffc -l dolfin -f split_implementation BoundaryFunction.form.

cell = "tetrahedron"

K1 = VectorElement("Lagrange", cell, 1)
K2 = FiniteElement("Lagrange", cell, 1)
K = K2

q = TestFunction(K)
P = TrialFunction(K)
U = Function(K1)


a = dot(grad(P), grad(q)) * dx
L=-(q*div(U))*dx

compile([a, L, M, element], "BF", {'language': 'dolfin', 'blas': False, 'form_postfix': True, 'precision': '15', 'cpp optimize': False, 'split_implementation': True, 'quadrature_points': False, 'output_dir': '.', 'representation': 'tensor', 'cache_dir': None, 'optimize': False})
