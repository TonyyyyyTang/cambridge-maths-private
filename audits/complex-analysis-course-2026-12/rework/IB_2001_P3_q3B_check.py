"""Blind audit check for IB/2001/P3/q3B (Claude Opus 5.5 fresh auditor)."""
import numpy as np
import sympy as sp

z, a, u = sp.symbols('z a u')
p = z**4 - a*(z - 1)*(z**2 - 1) - sp.Rational(1, 2)

# Identity used for a = 5: p = (z^2-1)(z-2)(z-3) + 1/2
assert sp.expand(p.subs(a, 5) - ((z**2 - 1)*(z - 2)*(z - 3) + sp.Rational(1, 2))) == 0
print("a=5 identity p = (z^2-1)(z-2)(z-3) + 1/2: OK")

r2 = sp.sqrt(2)
# a = 1/3 bound: (1/3)(sqrt2+1)*3 + 1/2 < 4
b13 = sp.Rational(1, 3)*(r2 + 1)*3 + sp.Rational(1, 2)
print("a=1/3: bound on |a(z-1)(z^2-1)+1/2| =", sp.nsimplify(b13), "=", float(b13), "< 4:", bool(b13 < 4))

# a = 12: min over |z|=sqrt2 of |z-1|^2|z+1|; with u = 2 sqrt2 cos(theta):
# |z-1|^2 = 3-u, |z+1| = sqrt(3+u); F(u)^2 = (3-u)^2 (3+u) on [-2sqrt2, 2sqrt2]
F2 = (3 - u)**2*(3 + u)
crit = sp.solve(sp.diff(F2, u), u)
cands = [c for c in crit if -2*r2 <= c <= 2*r2] + [-2*r2, 2*r2]
vals = {c: sp.sqrt(sp.simplify(F2.subs(u, c))) for c in cands}
m = min(vals.values(), key=lambda v: float(v))
print("a=12: candidates", {str(k): sp.nsimplify(sp.radsimp(v)) for k, v in vals.items()})
print("a=12: min |z-1|^2|z+1| =", sp.radsimp(m), "~", float(m), "; 12*min =", float(12*m), "> 4.5:", bool(12*m > sp.Rational(9, 2)))
# brute-force sanity check on the circle
th = np.linspace(0, 2*np.pi, 200001)
zz = np.sqrt(2)*np.exp(1j*th)
print("  numeric min of 12|z-1|^2|z+1| - |z^4-1/2| on circle:", (12*np.abs(zz-1)**2*np.abs(zz+1) - np.abs(zz**4-0.5)).min())

# a = 5: |(z^2-1)(z-2)(z-3)| >= 1*(2-sqrt2)(3-sqrt2) = 8-5sqrt2 > 1/2
b5 = (2 - r2)*(3 - r2)
print("a=5: lower bound", sp.expand(b5), "~", float(b5), "> 1/2:", bool(b5 > sp.Rational(1, 2)))
print("  numeric min |(z^2-1)(z-2)(z-3)| on circle:", np.abs((zz**2-1)*(zz-2)*(zz-3)).min())

# Direct root counts
for aval in [sp.Rational(1, 3), 12, 5]:
    coeffs = [float(c) for c in sp.Poly(p.subs(a, aval), z).all_coeffs()]
    roots = np.roots(coeffs)
    inside = [r for r in roots if abs(r) < np.sqrt(2)]
    print(f"a={aval}: roots", np.round(roots, 6), "|r|", np.round(np.abs(roots), 6), "-> inside:", len(inside))
    # argument principle numerically on |z| = sqrt2
    P = np.polyval(coeffs, zz)
    wind = np.sum(np.diff(np.unwrap(np.angle(P))))/(2*np.pi)
    print(f"   winding number of p on |z|=sqrt2: {wind:.6f}")
