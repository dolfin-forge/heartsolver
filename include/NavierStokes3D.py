from ffc import *

# Reserved variables for forms
(a, L, M) = (None, None, None)

# Reserved variable for element
element = None

# (C) 2005 Johan Jansson (johanjan@math.chalmers.se)
# Licensed under the GNU GPL Version 2
#
# First added:  2005
# Last changed: 2006-03-28
# Last modified: 2017-06-25 by Jeannette Spuhler

# The bilinear form for the incompressible Navier-Stokes equations (velocity)
# Compile this form with FFC: ffc -l dolfin -f split_implementation NavierStokes3D.form

#import Numeric
cell = "tetrahedron"

K1 = VectorElement("Lagrange", cell, 1)
# Dimension of domain
d = K1.cell_dimension()
K2 = FiniteElement("Lagrange", cell, 1)
K3 = FiniteElement("Discontinuous Lagrange", cell, 0)
K4 = VectorElement("Discontinuous Lagrange", cell, 0)
K5 = VectorElement("Discontinuous Lagrange", cell, 0, d * d)
vector = VectorElement("Lagrange", cell, 1)

K = K1

v = TestFunction(K)
U1 = TrialFunction(K)
UP = Function(K)        # Velocity previous iteration
U0 = Function(K)        # Velocity previous time step

UPm = Function(K4)      # Average velocity previous iteration
WP = Function(K)        # Mesh velocity previous iteration
WPm = Function(K4)      # Average mesh velocity previous iteration
P = Function(K2)        # Pressure
#nu = Function(K3)       # Kinematic viscosity
d1 = Function(K3)       # Stabilization parameter
d2 = Function(K3)       # Stabilization parameter
rho = Function(K3)      # Density
phi = Function(K3)      # Phase function to mark solid and fluid subdomains
sigma = Function(K5)
ff = Function(K)        # Source function
mu = Function(K3)       # Dynamic viscosity (fluid)/Shear modulus (solid)
lmbda = Function(K3)    # Lame parameter
k = Function(K3)        # Time step size
n = Function(vector)    # Facet normal
alpha =  Function(K3)   # Phase function to mark open/closed part of boundary
enblad = Function(K3)
#alpha =  Function(K4)
indicator = Function(K2)
phi_porous = Function(K3) # Phase function to mark porous parts
K_inv = Function(K3)    # Iverse of permeability

def tomatrix(q):
    return [ [q[d * i + j] for i in range(d)] for j in range(d) ]

def ugradu(u, v):
    return [dot(u, grad(v[i])) for i in range(d)]

def epsilon(u):
    return 0.5 * (grad(u) + transp(grad(u)))

def E(e, mu, lmbda):
    Ee = mult(2.0 * mu, e) + mult(lmbda, mult(trace(e), Identity(d)))
    return Ee

def surface(v,indicator):
    return [mult(v[i],indicator) for i in range(d) ]

UPale = UP - WP
UPalem = UPm - WPm

sigmaM = tomatrix(sigma)

Sf = mult(P, Identity(d)) - mult(mu, grad(UP))
Ss = mult(P, Identity(d)) - mult(1.0, sigmaM)
S = mult(phi, Sf) + mult(1.0 - phi, Ss)

def f(u, v):
    return -dot(mult(rho, ugradu(UPale, u)), v) + \
        dot(S, grad(v)) + \
        -mult((1.0 - phi_porous), mult(mu, brink(UPalem, v))) + \
        -mult(enblad, mult(mu, brink(UPalem, v))) + \
        -mult(d1, dot(mult(rho, ugradu(UPalem, u)), mult(rho, ugradu(UPalem, v)))) + \
        -dot(mult(d2, div(u)), div(v)) + \
        dot(mult(1.0 - phi, ff), v)


def dfdu(u, k, v):
    return -dot(mult(rho, ugradu(UPalem, u)), v) + \
        -mult(1 - phi, mult(k, dot(E(epsilon(u), mu, lmbda), grad(v)))) + \
        -mult(phi, mult(mu, dot(grad(u), grad(v)))) + \
        -mult((1.0 - phi_porous), mult(mu, brink(u, v))) + \
        -mult(enblad, mult(mu, brink(u, v))) + \
        -mult(d2, dot(div(u), div(v))) + \
        -mult(d1, dot(mult(rho, ugradu(UPalem, u)), mult(rho, ugradu(UPalem, v))))
        


# cG(1)
def F(u, u0, k, v):
    uc = mult(0.5, u + u0)
    return (-dot(mult(rho, u), v) + dot(mult(rho, u0), v) + mult(k, f(uc, v)))

def dFdu(u, u0, k, v):
    uc = mult(0.5, u)
    return (-dot(mult(rho, u), v) + mult(k, dfdu(uc, k, v)))

def SB(u, u0, k, v):
    uc = mult(0.5, u+u0)
    return [dot(n, grad(uc[i])) for i in range(d)]

def dSdu(u, u0, k, v):
    uc = mult(0.5, u)
    return [dot(n, grad(uc[i])) for i in range(d)]
 

# Brinkman term
def brink(u, v):
    K_invm = mult(K_inv, Identity(d))
    return dot([dot(K_invm[i],u) for i in range(d)],v)


SP = mult(P, Identity(d))

Sn = [dot(SP[i], n) for i in range(d)]
UC=mult(0.5,U0+UP)

#with pressure on wall
a = (dFdu(U1, U0, k, v))*dx + mult(alpha,mult(k,mult(mu,dot(dSdu(U1, U0, k, v),v))))*ds
#a = (dFdu(U1, U0, k, v)) * dx

#L = (dFdu(UP, U0, k, v) - F(UP, U0, k, v)) * dx

#with pressure on wall
L = dFdu(UP, U0, k, v)*dx + mult(alpha, mult(k,mult(mu,dot(dSdu(UP, U0, k, v),v))))*ds - F(UP, U0, k, v)*dx + mult(alpha,mult(k,dot(Sn,v)))*ds - mult(alpha,mult(k,mult(mu,dot(SB(UP, U0, k, v),v))))*ds


compile([a, L, M, element], "/content/drive/MyDrive/NavierStokes3D", {'language': 'dolfin', 'blas': False, 'form_postfix': True, 'precision': '15', 'cpp optimize': False, 'split_implementation': True, 'quadrature_points': False, 'output_dir': '.', 'representation': 'tensor', 'cache_dir': None, 'optimize': False})
