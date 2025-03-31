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
# Compile this form with FFC: ffc -l dolfin -f split_implementation NavierStokes3.form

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
UP = Function(K)
U0 = Function(K)

UPm = Function(K4)
WP = Function(K)
WPm = Function(K4)
P = Function(K2)
nu = Function(K3)
d1 = Function(K3)
d2 = Function(K3)
rho = Function(K3)
phi = Function(K3)
sigma = Function(K5)
ff = Function(K)
mu = Function(K3)
lmbda = Function(K3)
k = Function(K3)
n   = Function(vector)
alpha =  Function(K3)
beta_n = Function(K3) #normal penalty parameter
beta_t = Function(K3) #tangential penalty parameter
#alpha =  Function(K4)
indicator =  Function(K2)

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

#definitions needed for the weak BC terms
un = dot(UPale,n)
vn = dot(v,n)
ut = [UPale[i] - mult(un,n)[i] for i in range(d)]
vt = [v[i] - mult(vn,n)[i] for i in range(d)]

sigmaM = tomatrix(sigma)

Sf = mult(P, Identity(d)) - mult(nu, grad(UP))
Ss = mult(P, Identity(d)) - mult(1.0, sigmaM)
S = mult(phi, Sf) + mult(1.0 - phi, Ss)

def f(u, v):
    return -dot(ugradu(UPale, u), v) - dot(mult(nu, grad(u)), grad(v)) + mult(P, div(v))\
        -dot(mult(d2, div(u)), div(v)) + \
	-mult(d1, dot(ugradu(UPalem, u), ugradu(UPalem, v))) +  dot(mult(1.0 - phi, ff), v)


def dfdu(u, k, v):
    return -dot(ugradu(UPalem, u), v) + \
    	-mult(1 - phi, mult(k, dot(E(epsilon(u), mu, lmbda), grad(v)))) + \
	-mult(phi, mult(nu, dot(grad(u), grad(v)))) + \
    	-mult(d2, dot(div(u), div(v))) + \
	-mult(d1, dot(ugradu(UPalem, u), ugradu(UPalem, v)))
        


# cG(1)
def F(u, u0, k, v):
    uc = mult(0.5, u + u0)
    return (-dot(u, v) + dot(u0, v) + mult(k, f(uc, v)))

def dFdu(u, u0, k, v):
    uc = mult(0.5, u)
    return (-dot(u, v) + mult(k, dfdu(uc, k, v)))

def S(u, u0, k, v):
    uc = mult(0.5, u+u0)
    return [dot(n, grad(uc[i])) for i in range(d)]

def dSdu(u, u0, k, v):
    uc = mult(0.5, u)
    return [dot(n, grad(uc[i])) for i in range(d)]
   
    

SP = mult(P, Identity(d))

Sn = [dot(SP[i], n) for i in range(d)]
UC=mult(0.5,U0+UP)

#with pressure on wall
#old:
#a = (dFdu(U1, U0, k, v)) * dx+mult(alpha,mult(k,mult(nu,dot(dSdu(U1, U0, k, v),v))))*ds
##a = (dFdu(U1, U0, k, v)) * dx
#new:
a = (dFdu(U1, U0, k, v)) * dx+mult(alpha,mult(k,mult(nu,dot(dSdu(U1, U0, k, v),v))))*ds + (mult(beta_n,mult(un,vn)) + mult(beta_t,sum([ut[i]*vt[i] for i in range(d)])))*ds(1)

#L = (dFdu(UP, U0, k, v) - F(UP, U0, k, v)) * dx

#with pressure on wall
#old:
#L = dFdu(UP, U0, k, v)*dx +mult(alpha, mult(k,mult(nu,dot(dSdu(UP, U0, k, v),v))))*ds- F(UP, U0, k, v) * dx+mult(alpha,mult(k,dot(Sn,v)))*ds-mult(alpha,mult(k,mult(nu,dot(S(UP, U0, k, v),v))))*ds
#new:
L = dFdu(UP, U0, k, v)*dx +mult(alpha, mult(k,mult(nu,dot(dSdu(UP, U0, k, v),v))))*ds- F(UP, U0, k, v) * dx+ \
    mult(alpha,mult(k,dot(Sn,v)))*ds-mult(alpha,mult(k,mult(nu,dot(S(UP, U0, k, v),v))))*ds + (mult(beta_n,mult(un,vn)) + mult(beta_t,sum([ut[i]*vt[i] for i in range(d)])))*ds(1)


compile([a, L, M, element], "/content/drive/MyDrive/NavierStokes3D", {'language': 'dolfin', 'blas': False, 'form_postfix': True, 'precision': '15', 'cpp optimize': False, 'split_implementation': True, 'quadrature_points': False, 'output_dir': '.', 'representation': 'tensor', 'cache_dir': None, 'optimize': False})
