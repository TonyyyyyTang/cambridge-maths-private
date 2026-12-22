"""Blind-audit checks for IB/2017/P3/q5G (Opus 5.6 auditor)."""
import sympy as sp
import numpy as np

x, y, z, h, th = sp.symbols('x y z h theta', real=True)
c, s = sp.cos(h), sp.sin(h)      # h = phi/2
C, S = sp.cos(2*h), sp.sin(2*h)
x1, z1 = x*C+z*S, -x*S+z*C       # rotation about the y-axis by phi

# 1. N*conj(D) = (1-z)(x'+iy), |D|^2 = (1-z)(1-z') modulo x^2+y^2+z^2=1
N = c*(x+sp.I*y)-s*(1-z)
D = s*(x+sp.I*y)+c*(1-z)
Db = s*(x-sp.I*y)+c*(1-z)
def red(e):
    e = sp.expand(sp.expand_trig(sp.expand(e)))
    e = sp.expand(e.subs(y**2, 1-x**2-z**2))
    return sp.simplify(e)
assert red(N*Db-(1-z)*(x1+sp.I*y)) == 0
assert red(D*Db-(1-z)*(1-z1)) == 0
print("y-axis rotation identities on the sphere: ok")

# 2. SU(2) membership
B = sp.Matrix([[c, -s], [s, c]])
A = sp.diag(sp.exp(sp.I*th/2), sp.exp(-sp.I*th/2))
for M in (A, B):
    assert sp.simplify(M.det()) == 1 and sp.simplify(M*M.H-sp.eye(2)) == sp.zeros(2)
print("generators lie in SU(2): ok")

# 3. random products of generators versus the induced Mobius maps; Euler decomposition
rng = np.random.default_rng(1)
Rz = lambda a: np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
Ry = lambda a: np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])
Uz = lambda a: np.diag([np.exp(1j*a/2), np.exp(-1j*a/2)])
Uy = lambda a: np.array([[np.cos(a/2), -np.sin(a/2)], [np.sin(a/2), np.cos(a/2)]])
pi = lambda p: (p[0]+1j*p[1])/(1-p[2])
worst = 0
for _ in range(2000):
    q, _r = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q = -q
    b = np.arccos(np.clip(q[2, 2], -1, 1)); a = np.arctan2(q[1, 2], q[0, 2]); g = np.arctan2(q[2, 1], -q[2, 0])
    assert np.allclose(Rz(a)@Ry(b)@Rz(g), q, atol=1e-7)
    U = Uz(a)@Uy(b)@Uz(g)
    assert np.allclose(U@U.conj().T, np.eye(2)) and abs(np.linalg.det(U)-1) < 1e-12
    p = rng.normal(size=3); p /= np.linalg.norm(p)
    w = pi(p); lhs = pi(q@p); rhs = (U[0, 0]*w+U[0, 1])/(U[1, 0]*w+U[1, 1])
    worst = max(worst, abs(lhs-rhs)/(1+abs(lhs)))
assert worst < 1e-7
print("2000 random rotations, worst relative error %.1e" % worst)

# 4. exceptional points: N -> cot(phi/2), S -> -tan(phi/2)
assert sp.simplify(S/(1-C)-c/s) == 0 and sp.simplify(-S/(1+C)+s/c) == 0
print("images of the poles: ok")
print("ALL CHECKS PASSED")
