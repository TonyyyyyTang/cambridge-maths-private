"""Blind audit check, IB/2008/P1/q2G (Claude Opus 5.6 auditor, 2026-12-22)."""
import sympy as sp, numpy as np
t = sp.symbols('t', real=True)
c, s = sp.cos, sp.sin
# In an orthonormal basis (v,e1,e2): R(t) = S_{t/2} S_0
def S(phi):  # reflection in the plane spanned by v and cos(phi)e1+sin(phi)e2
    return sp.Matrix([[1,0,0],[0,c(2*phi),s(2*phi)],[0,s(2*phi),-c(2*phi)]])
R = sp.Matrix([[1,0,0],[0,c(t),-s(t)],[0,s(t),c(t)]])
assert sp.simplify(S(t/2)*S(0)-R) == sp.zeros(3)
n = sp.Matrix([0,-s(t/2),c(t/2)])
assert (S(t/2)-(sp.eye(3)-2*n*n.T)).applyfunc(sp.simplify) == sp.zeros(3)
print("symbolic: S_{t/2} S_0 = R(t); S_{t/2} = I - 2nn^T with n = (0,-sin t/2,cos t/2)")
# Random SO(3), plus I and a half-turn: follow the proof numerically
rng = np.random.default_rng(1)
Ms = [np.eye(3), np.diag([1.,-1.,-1.]), np.diag([-1.,-1.,1.])]
while len(Ms) < 500:
    Q,_ = np.linalg.qr(rng.normal(size=(3,3)))
    Ms.append(Q if np.linalg.det(Q) > 0 else -Q)
worst = 0
for A in Ms:
    assert abs(np.linalg.det(A-np.eye(3))) < 1e-12
    v = np.linalg.svd(A-np.eye(3))[2][-1]
    e1 = np.linalg.svd(v[None])[2][1]; e2 = np.cross(v,e1)
    th = np.arctan2(e2@A@e1, e1@A@e1)
    n1 = -np.sin(th/2)*e1+np.cos(th/2)*e2
    H = lambda n: np.eye(3)-2*np.outer(n,n)
    worst = max(worst, abs(H(n1)@H(e2)-A).max(), abs(A@v-v).max())
assert worst < 1e-12
print("numeric: 500 matrices (incl. I and half-turns), max error %.1e" % worst)
