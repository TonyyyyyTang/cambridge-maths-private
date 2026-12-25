import sympy as sp, numpy as np
from scipy import integrate
from sympy.vector import CoordSys3D, curl, divergence
C=CoordSys3D('C');I0,A,l,s=sp.symbols('I a l sigma',positive=True)
# J = J(x,y,z) k: curl=0, div=0 force all three partials to vanish
J=sp.Function('J')(C.x,C.y,C.z);F=J*C.k
sol=sp.solve(list(curl(F).to_matrix(C))+[divergence(F)],[sp.diff(J,q) for q in (C.x,C.y,C.z)],dict=True)
print(sol);assert set(sol[0].values())=={0} and len(sol[0])==3
# Ohmic dissipation and total current by integration over the wire
r,t,z=sp.symbols('r t z',positive=True);j=I0/(sp.pi*A**2)
assert sp.simplify(sp.integrate(j*r,(r,0,A),(t,0,2*sp.pi))-I0)==0
P=sp.integrate(j**2/s*r,(r,0,A),(t,0,2*sp.pi),(z,0,l));R=j/s*l/I0
assert sp.simplify(P-I0**2*R)==0 and sp.simplify(R-l/(s*sp.pi*A**2))==0
# bent wire: E = K/rho in the azimuthal direction is curl- and divergence-free, and tangential to the surface
rho=sp.sqrt(C.x**2+C.y**2);E=(-C.y*C.i+C.x*C.j)/rho**2
assert sp.simplify(curl(E).to_matrix(C)).is_zero_matrix and sp.simplify(divergence(E))==0
for R0,a in ((3.,1.),(10.,1.)):
  q=integrate.quad(lambda X:2*np.sqrt(a*a-X*X)/(R0+X),-a,a)[0]
  assert abs(q-2*np.pi*(R0-np.sqrt(R0**2-a*a)))<1e-7
  print("bent/straight resistance",np.pi*a*a/(R0*q),"approx",1-a*a/(4*R0**2))
print("ALL PASS")
