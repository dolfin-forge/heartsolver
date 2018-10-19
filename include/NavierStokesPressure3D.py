from ffc import *

# Reserved variables for forms
(a, L, M) = (None, None, None)

# Reserved variable for element
element = None

# Copyright (c) 2005 Johan Jansson (johanjan@math.chalmers.se)
# Licensed under the GNU GPL Version 2
#
# First added:  2005
# Last changed: 2006-03-28
#
# The bilinear form for the incompressible Navier-Stokes equations
# Compile this form with FFC: ffc Elasticity.form.

cell = "tetrahedron"

K1 = VectorElement("Lagrange", cell, 1)
# Dimension of domain
d = K1.cell_dimension()
K2 = FiniteElement("Lagrange", cell, 1)
K3 = FiniteElement("Discontinuous Lagrange", cell, 0)
K4 = VectorElement("Discontinuous Lagrange", cell, 0)
vector = VectorElement("Lagrange", cell, 1)

K = K2

q = TestFunction(K)
P = TrialFunction(K)
U = Function(K1)
U0 = Function(K1)

nu = Function(K3)
d1 = Function(K3)
d2 = Function(K3)
d3 = Function(K3)
UPm = Function(K4)
WPm = Function(K4)
n   = Function(vector)

SP = mult(P, Identity(d))
Sn = [dot(SP[i], n) for i in range(d)]

def ugradu(u, v):
    return [dot(u, grad(v[i])) for i in range(d)]

#eps =  d1

#eps = 0.0
eps = 1.0e-4

#L = (-d1*dot(div(U), q)) * dx

#re-write pressure form with crank nicolson
uc= mult(0.5, U + U0)
UPalem = UPm - WPm

a = (dot(mult(eps, P), q) + mult(d1, dot(grad(P), grad(q)))) * dx

#a = mult(d1, dot(grad(P), grad(q))) * dx
#L = (-d1*dot(ugradu(UPalem,uc),grad(q))-(q*div(uc)))*dx

#a = mult(d1,(dot(Sn, grad(q))))*ds-mult(d1, dot(P, div(grad(q))))* dx
#L=(d1*dot(ugradu(UPalem,uc),grad(q))+(q*div(uc)))*dx+mult(d1,(dot(Sn, grad(q))))*ds
L=(-d1*dot(ugradu(UPalem,uc),grad(q))-(q*div(uc)))*dx


compile([a, L, M, element], "NavierStokesPressure3D", {'language': 'dolfin', 'blas': False, 'form_postfix': True, 'precision': '15', 'cpp optimize': False, 'split_implementation': True, 'quadrature_points': False, 'output_dir': '.', 'representation': 'tensor', 'cache_dir': None, 'optimize': False})
