"""Blind audit check: IB/fluid-dynamics/sheet-3/qx15 (river of varying width)."""
import sympy as sp
import numpy as np

s, F, g, H, U, W, w, h = sp.symbols('s F g H U W w h', positive=True)
f = s*(1 + F**2/2 - F**2*s**2/2)

# 1. relation from Bernoulli + mass
hB = sp.solve(sp.Eq(U**2/2 + g*H, (s*U)**2/2 + g*h), h)[0]
Wow = (s*U)*hB/(U*H)                       # W/w = u h/(U H)
assert sp.simplify(Wow - f.subs(F, U/sp.sqrt(g*H))) == 0
print("relation W/w = f(u/U): ok")

# 2. maximum, critical condition
sc = sp.sqrt((2 + F**2)/3)/F
fm = ((2 + F**2)/3)**sp.Rational(3, 2)/F
assert sp.simplify(sp.diff(f, s).subs(s, sc)) == 0
assert sp.simplify(f.subs(s, sc) - fm) == 0
hc = 1 + F**2/2*(1 - sc**2)
assert sp.simplify(F**2*sc**2/hc - 1) == 0
print("max at s_c, value ((2+F^2)/3)^{3/2}/F, local Froude number 1: ok")

# 3. downstream root
sV = (sp.sqrt(1 + 8/F**2) - 1)/2
assert sp.simplify(sp.expand(f - 1 + (s - 1)*(F**2*s*(s + 1)/2 - 1))) == 0
assert sp.simplify(sp.expand(sV**2 + sV - 2/F**2)) == 0
hV = F**2/4*(1 + sp.sqrt(1 + 8/F**2))
assert sp.simplify(sp.expand(hV*sV)) == 1
assert sp.simplify(sp.expand(1 + F**2/2*(1 - sV**2) - hV)) == 0
print("V/U, depth/H (mass and Bernoulli both satisfied): ok")

# 4. ordering, for many F, and a direct march through a throat
for Fv in [0.05, 0.3, 0.7, 0.95, 1.05, 1.5, 3, 10]:
    a, c, m = [float(e.subs(F, Fv)) for e in (sV, sc, fm)]
    assert min(1, a) < c < max(1, a) and m > 1
    assert (a > 1) == (Fv < 1)
    fn = lambda t: t*(1 + Fv**2/2 - Fv**2*t**2/2)
    t = np.linspace(1, a, 20001)[1:-1]
    assert fn(t).min() > 1 and abs(fn(t).max() - m) < 1e-6*m
    r = np.roots([-Fv**2/2, 0, 1 + Fv**2/2, -1])
    assert min(abs(r - a)) < 1e-7 and sum(r.real > 0) == 2
print("s_c strictly between 1 and V/U; V>U iff F<1; f>1 between: ok")
assert sp.simplify(sV.subs(F, 1)) == 1
print("F=1 gives V=U only: ok")
print("ALL PASS")
