"""Blind audit check for IB/2022/P2/q12A (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
from scipy.integrate import quad
import numpy as np

z = sp.symbols('z')
f = z*sp.exp(sp.I*z)/(1+z**4)
a1 = sp.exp(sp.I*sp.pi/4); a2 = sp.exp(3*sp.I*sp.pi/4)
# confirm these are the upper-half-plane roots of 1+z^4
roots = sp.Poly(1+z**4, z).all_roots()
uhp = [r for r in roots if sp.im(sp.N(r)) > 0]
print("UHP roots:", [sp.N(r, 6) for r in uhp])
res = sum(sp.residue(f, z, a) for a in (a1, a2))
I_full = sp.simplify(sp.expand_complex(2*sp.pi*sp.I*res))
print("2*pi*i*sum Res =", I_full)
closed = sp.pi*sp.exp(-1/sp.sqrt(2))*sp.sin(1/sp.sqrt(2))
print("Re part (should be 0):", sp.simplify(sp.re(I_full)))
print("Im part - pi e^{-1/sqrt2} sin(1/sqrt2):", sp.simplify(sp.im(I_full) - closed))
print("closed form value:", sp.N(closed, 15))
# numerical value of the real integral by oscillatory quadrature (QAWF on [0,inf), even integrand)
val, err = quad(lambda x: x/(1+x**4), 0, np.inf, weight='sin', wvar=1.0)
print("numeric 2*int_0^inf x sin x/(1+x^4):", 2*val, "err", err)
print("difference:", 2*val - float(closed))
# residue formula P(a)e^{ia}/Q'(a) check at each pole
for a in (a1, a2):
    print("Res via P/Q' minus sympy residue:", sp.N(a*sp.exp(sp.I*a)/(4*a**3) - sp.residue(f, z, a), 15))
