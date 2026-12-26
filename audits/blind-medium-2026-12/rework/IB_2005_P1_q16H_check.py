"""Uniform sphere: potential from the raw Coulomb integral, both energies, and the identity for another density."""
import numpy as np, sympy as sp
from scipy.integrate import quad
eps, rho0, R = 0.7, 1.3, 1.9
def phi_c(s, dens, top):
    # Coulomb integral in shells; the angular integral is done numerically
    def shell(t):
        # c = 1-v^2 removes the near-singularity at c=1 when t is close to s
        ang = quad(lambda v: 2*v/np.sqrt((s-t)**2+2*s*t*v*v), 0, np.sqrt(2), limit=200, points=[min(1., abs(s-t))])[0]
        return dens(t)*t*t*2*np.pi*ang
    pts = [s] if 0 < s < top else None
    return quad(shell, 0, top, points=pts, limit=200)[0]/(4*np.pi*eps)
phi = lambda r: rho0*(3*R*R-r*r)/(6*eps) if r < R else rho0*R**3/(3*eps*r)
for s in (0.3, 1.1, 1.7, 2.4, 6.0):
    v = phi_c(s, lambda t: rho0, R); assert abs(v-phi(s)) < 1e-6*abs(v), (s, v, phi(s))
print("sphere potential = Coulomb integral at 5 radii: OK")
r, e, p, a = sp.symbols('r epsilon rho a', positive=True)
Ein, Eout = p*r/(3*e), p*a**3/(3*e*r**2)
pin, pout = p*(3*a**2-r**2)/(6*e), p*a**3/(3*e*r)
W1 = sp.integrate(p*pin*4*sp.pi*r**2, (r, 0, a))/2
W2 = e/2*(sp.integrate(Ein**2*4*sp.pi*r**2, (r, 0, a))+sp.integrate(Eout**2*4*sp.pi*r**2, (r, a, sp.oo)))
target = 4*sp.pi*p**2*a**5/(15*e)
assert sp.simplify(W1-target) == 0 and sp.simplify(W2-target) == 0
assert sp.simplify(-sp.diff(pin, r)-Ein) == 0 and sp.simplify(-sp.diff(pout, r)-Eout) == 0
print("both energy integrals = 4 pi rho^2 R^5/(15 eps0): OK")
# work of building the sphere shell by shell, an independent route
s = sp.symbols('s', positive=True)
W3 = sp.integrate((sp.Rational(4,3)*sp.pi*s**3*p)/(4*sp.pi*e*s)*4*sp.pi*s**2*p, (s, 0, a))
assert sp.simplify(W3-target) == 0; print("shell-by-shell assembly work agrees: OK")
# identity for a non-uniform localised density rho = exp(-r^2)
d = lambda t: np.exp(-t*t)
Q = lambda x: quad(lambda t: 4*np.pi*t*t*d(t), 0, x)[0]
A = 0.5*quad(lambda x: d(x)*4*np.pi*x*x*phi_c(x, d, 8.), 0, 6, epsrel=1e-6)[0]
B = eps/2*quad(lambda x: 4*np.pi*x*x*(Q(x)/(4*np.pi*eps*x*x))**2, 1e-9, np.inf, epsrel=1e-8)[0]
print("Gaussian density energies", A, B); assert abs(A-B) < 1e-5*B
Z = sp.symbols('Z', positive=True)
v, q = sp.symbols('v q', positive=True)
En = target.subs(p, q/v).subs(a, (3*Z*v/(4*sp.pi))**sp.Rational(1, 3))
assert sp.simplify(Z*sp.diff(sp.log(En), Z)-sp.Rational(5, 3)) == 0; print("d ln E/d ln Z = 5/3: OK")
