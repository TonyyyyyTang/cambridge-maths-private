"""Blind-audit check for IB/2004/P4/q14E (Claude Opus 5.5 fresh auditor)."""
import numpy as np
import sympy as sp

# --- symbolic identities -------------------------------------------------
z, c, d = sp.symbols('z c delta')
p = z**3 + sp.I*c*z + 8
# z^3+8 = (z+2)(z^2-2z+4)
assert sp.expand((z + 2)*(z**2 - 2*z + 4) - (z**3 + 8)) == 0
# with gamma = -2 + delta: gamma^2 - 2 gamma + 4 = 12 - 6 delta + delta^2
g = -2 + d
assert sp.expand(g**2 - 2*g + 4 - (12 - 6*d + d**2)) == 0
# p(iy) = (8 - c y) - i y^3
y = sp.symbols('y', real=True)
assert sp.expand(p.subs(z, sp.I*y) - ((8 - c*y) - sp.I*y**3)) == 0
# implicit derivative of the root at c=0, z=-2
dz = -sp.diff(p, c)/sp.diff(p, z)
print("dgamma/dc at c=0, gamma=-2:", sp.simplify(dz.subs({c: 0, z: -2})))
print("symbolic identities: ok")

# --- worst-case bound for Re(A conj B) with |delta|<=1/2 ------------------
# Re(A conj B) >= ReA*ReB - |ImA||ImB| >= 1.5*8.75 - 0.5*3.25
print("lower bound Re(A conj B):", sp.Rational(3, 2)*sp.Rational(35, 4) - sp.Rational(1, 2)*sp.Rational(13, 4))
# brute-force check over the disc |delta|<=1/2
rr, tt = np.meshgrid(np.linspace(0, 0.5, 201), np.linspace(0, 2*np.pi, 721))
D = rr*np.exp(1j*tt)
val = ((2 - D)/(12 - 6*D + D**2)).real
print("min Re[(2-delta)/(12-6delta+delta^2)] on |delta|<=1/2:", val.min())
assert val.min() > 0

# --- numerical root locations for c in (0,1) ------------------------------
worst = dict(maxmod=0, minImg=np.inf, maxdelta_ratio=0)
for cv in np.linspace(1e-4, 1 - 1e-4, 4000):
    r = np.roots([1, 0, 1j*cv, 8])
    assert np.all(np.abs(r) < 3)
    q1 = [w for w in r if w.real > 0 and w.imag > 0]
    q4 = [w for w in r if w.real > 0 and w.imag < 0]
    lh = [w for w in r if w.real < 0]
    assert len(q1) == 1 and len(q4) == 1 and len(lh) == 1
    gam = lh[0]
    worst['maxmod'] = max(worst['maxmod'], np.abs(r).max())
    worst['minImg'] = min(worst['minImg'], gam.imag)
    worst['maxdelta_ratio'] = max(worst['maxdelta_ratio'], abs(gam + 2)/cv)
print("max |root| over c in (0,1):", worst['maxmod'])
print("min Im gamma over c in (0,1):", worst['minImg'], "(positive for all sampled c)")
print("max |gamma+2|/c :", worst['maxdelta_ratio'], "(< 3 as proved)")
for cv in [0.01, 0.1, 1/6, 0.5, 0.99]:
    r = np.roots([1, 0, 1j*cv, 8])
    print(f"c={cv:.4f}: roots", np.round(sorted(r, key=lambda w: w.real), 6), " c/6 =", round(cv/6, 6))

# --- winding numbers on the quarter-disc contours (R=3) -------------------
def winding(path):
    v = path[0]
    vals = np.array([v(t) for t in path[1]])
    ang = np.unwrap(np.angle(vals))
    return ang[-1] - ang[0]

def quarter(cv, quadrant):
    P = lambda w: w**3 + 1j*cv*w + 8
    n = 20001
    s = np.linspace(0, 1, n)
    if quadrant == 1:
        segs = [3*s, 3*np.exp(1j*np.pi/2*s), 3j*(1 - s)]
    else:
        segs = [-3j*s, 3*np.exp(1j*np.pi/2*(s - 1)), 3*(1 - s)]
    tot = 0
    for seg in segs:
        ang = np.unwrap(np.angle(P(seg)))
        tot += ang[-1] - ang[0]
    return tot/(2*np.pi)

for cv in [0.05, 0.5, 0.95]:
    print(f"c={cv}: zeros in Q1 quarter-disc = {quarter(cv,1):.6f}, Q4 = {quarter(cv,4):.6f}")
    # closed-form arc increments from the rework
    a1 = 2*np.pi - np.arctan(27/(8 - 3*cv)) - np.arctan(3*cv/35)
    a4 = 2*np.pi + np.arctan(3*cv/35) - np.arctan(27/(8 + 3*cv))
    P = lambda w: w**3 + 1j*cv*w + 8
    th = np.linspace(0, np.pi/2, 20001)
    num1 = np.unwrap(np.angle(P(3*np.exp(1j*th))))
    th4 = np.linspace(-np.pi/2, 0, 20001)
    num4 = np.unwrap(np.angle(P(3*np.exp(1j*th4))))
    assert abs((num1[-1] - num1[0]) - a1) < 1e-9 and abs((num4[-1] - num4[0]) - a4) < 1e-9
print("arc argument increments match closed forms: ok")
