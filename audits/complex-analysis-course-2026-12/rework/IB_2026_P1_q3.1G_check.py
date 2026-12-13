"""Blind audit check for IB/2026/P1/q3.1G (Claude Opus 5.5 auditor)."""
import sympy as sp
from mpmath import mp, quad, exp, pi, mpf, mpc, j
mp.dps = 30
z = sp.symbols('z')
f = 1/(z**2*(z+1)*(z+2))

# partial fractions
pf = sp.apart(f, z)
print("apart:", pf)
assert sp.simplify(pf - (-sp.Rational(3,4)/z + sp.Rational(1,2)/z**2 + 1/(z+1) - sp.Rational(1,4)/(z+2))) == 0

# (a) order-2 formula on f at 0: Res = d/dz[z^2 f] at 0
r0 = sp.diff(z**2*f, z).subs(z, 0)
print("(a) Res_0 via formula:", r0, " sympy:", sp.residue(f, z, 0))
assert r0 == sp.residue(f, z, 0) == -sp.Rational(3,4)

def claimed(n):
    """Coefficient of z^n in the annulus 1<|z|<2."""
    if n >= 0:
        return sp.Rational((-1)**(n+1), 2**(n+3))
    if n == -1:
        return sp.Rational(1, 4)
    if n == -2:
        return -sp.Rational(1, 2)
    k = -n
    return sp.Integer((-1)**(k-1))

fn = lambda w: 1/(w**2*(w+1)*(w+2))
rho = mpf('1.5')
for n in range(-8, 8):
    c = quad(lambda t: fn(rho*exp(j*t))*(rho*exp(j*t))**(-n), [k*pi/4 for k in range(9)])/(2*pi)
    cl = claimed(n)
    print(f"n={n:3d}: contour {complex(c).real:+.15f}{complex(c).imag:+.1e}j  claimed {cl}")
    assert abs(c - mpf(cl.p)/cl.q) < mpf('1e-20')

# truncated series vs f at a point of A
w = mpc('0.3', '1.4')  # |w| ~ 1.43
S = sum(mpf(claimed(n).p)/claimed(n).q * w**n for n in range(-200, 200))
print("series at w:", S, " f(w):", fn(w))
assert abs(S - fn(w)) < mpf('1e-20')
print("ALL CHECKS PASSED")
