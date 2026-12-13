"""Audit check for IB/2026/P4/q3G (Claude Opus 5.5 fresh auditor)."""
import numpy as np
import sympy as sp

z = sp.symbols('z')
p = z**6 + 15*z + 1

# (ii) Rouche inequalities (exact)
# |z|=2: |z^6| = 64 > 15*2 + 1 = 31 >= |15z+1|
assert 2**6 > 15*2 + 1
# |z|=1: |15z| = 15 > 1 + 1 = 2 >= |z^6 + 1|
assert 15 > 2
# no zeros on the circles: |p| >= 64-31 = 33 on |z|=2, |p| >= 15-2 = 13 on |z|=1
print("lower bounds on circles:", 64 - 31, 15 - 2)

# numerical sample of |p| on circles (sanity)
th = np.linspace(0, 2*np.pi, 200001)
for r in (1, 2):
    w = r*np.exp(1j*th)
    print(f"min |p| on |z|={r}:", np.abs(w**6 + 15*w + 1).min())

# roots and annulus count
roots = sp.Poly(p, z).nroots(n=30)
mods = sorted(abs(complex(r)) for r in roots)
print("moduli of roots:", [round(m, 12) for m in mods])
inside1 = sum(m < 1 for m in mods)
inside2 = sum(m < 2 for m in mods)
ann = sum(1 < m < 2 for m in mods)
print("in |z|<1:", inside1, " in |z|<2:", inside2, " in annulus:", ann)
assert (inside1, inside2, ann) == (1, 6, 5)

# winding-number check of the argument principle on each circle
def winding(r, N=400000):
    t = np.linspace(0, 2*np.pi, N+1)
    w = r*np.exp(1j*t)
    v = w**6 + 15*w + 1
    ang = np.unwrap(np.angle(v))
    return (ang[-1] - ang[0])/(2*np.pi)
print("winding |z|=1:", round(winding(1), 9), " |z|=2:", round(winding(2), 9))
assert round(winding(1)) == 1 and round(winding(2)) == 6

# (iii) connectedness is needed: U = D(0,1) u D(5,1),
# f_n = z/n on D(0,1), z on D(5,1): injective (images D(0,1/n), D(5,1) disjoint),
# sup|f_n - f| = 1/n -> 0, limit f = 0 on D(0,1), z on D(5,1): neither constant nor injective.
pts0 = np.array([0.1, -0.3+0.2j, 0.5j])
for n in (1, 10, 100):
    imgs0 = pts0/n
    assert np.all(np.abs(imgs0) < 1/n + 1e-15)
print("disconnected counterexample: sup|f_n-f| = 1/n; f(0.1)=f(0.5i)=0, f(5)=5")
print("ALL CHECKS PASSED")
