"""Blind audit check for IB/2015/P3/q14F (exact where possible)."""
import cmath, math, random
import numpy as np
import sympy as sp

# (i) exact fixed-point counts; the quadratic never vanishes at -d/c
a, b, c, d, z = sp.symbols('a b c d z')
q = c*z**2 + (d - a)*z - b
assert sp.simplify(q.subs(z, -d/c) - (a*d - b*c)/c) == 0
def fixed(A, B, C, D):
    s = set(sp.roots(sp.Poly(C*z**2 + (D - A)*z - B, z)).keys()) if (C != 0 or D != A) else set()
    return s | ({sp.oo} if C == 0 else set())
for M, n in [((1,1,0,1),1), ((2,0,0,1),2), ((2,3,0,1),2), ((0,-1,1,2),1), ((0,1,1,0),2), ((3,-1,1,1),1), ((0,-1,1,0),2)]:
    assert M[0]*M[3] != M[1]*M[2] and len(fixed(*M)) == n, M
print('(i) root never at pole; fixed-point counts 1 or 2 on samples: ok')

# (iii) symbolic: g(z)=(z-u)/(1+conj(u)z) scales 1+|z|^2 and differences correctly
x, y, p, r, s, t = sp.symbols('x y p r s t', real=True)
Z, U, W = x + sp.I*y, p + sp.I*r, s + sp.I*t
cj = sp.conjugate
num, den = Z - U, 1 + cj(U)*Z
assert sp.expand(num*cj(num) + den*cj(den) - (1 + Z*cj(Z))*(1 + U*cj(U))) == 0
assert sp.expand((Z-U)*(1+cj(U)*W) - (W-U)*(1+cj(U)*Z) - (Z-W)*(1+U*cj(U))) == 0
print('(iii) g preserves chordal distance (two identities): ok')

def inv(w):
    m = abs(w)**2
    return np.array([2*w.real, 2*w.imag, m - 1])/(m + 1)
def proj(v): return complex(v[0], v[1])/(1 - v[2])
def rot(ax, th):
    ax = ax/np.linalg.norm(ax)
    K = np.array([[0,-ax[2],ax[1]],[ax[2],0,-ax[0]],[-ax[1],ax[0],0]])
    return np.eye(3) + math.sin(th)*K + (1-math.cos(th))*K@K

rng = random.Random(14)
rc = lambda: complex(rng.gauss(0,1), rng.gauss(0,1))
for _ in range(300):
    # (ii) poles of a rotation project to fixed points with z2 = -1/conj(z1)
    ax = np.array([rng.gauss(0,1) for _ in range(3)]); ax /= np.linalg.norm(ax)
    R = rot(ax, rng.uniform(.1, 6.1))
    assert abs(np.linalg.eigvals(R) - 1).round(9).tolist().count(0) == 1
    assert abs(proj(-ax) + 1/proj(ax).conjugate()) < 1e-7*(1+abs(proj(-ax)))
    # (iii) T = g^-1 (lam g): |lam|=1 gives a rotation matrix by arg(lam)
    u = rc()
    g = lambda w: (w-u)/(1+u.conjugate()*w)
    gi = lambda w: (w+u)/(1-u.conjugate()*w)
    th = rng.uniform(.1, 6.1); lam = cmath.exp(1j*th)
    T = lambda w: gi(lam*g(w))
    P = np.array([inv(w) for w in (0.3+0j, 1j, -1+.5j)]).T
    Q = np.array([inv(T(w)) for w in (0.3+0j, 1j, -1+.5j)]).T
    M = Q@np.linalg.inv(P)
    assert np.allclose(M@M.T, np.eye(3), atol=1e-6) and np.linalg.det(M) > 0
    assert abs(np.trace(M) - 1 - 2*math.cos(th)) < 1e-6
    w = rc(); assert np.allclose(M@inv(w), inv(T(w)), atol=1e-6)
    # |lam|<1 attracts to z1=u; |lam|>1 attracts to z2
    for k, target in ((.6, u), (1/.6, -1/u.conjugate())):
        L = k*lam; w = rc()
        for _ in range(80): w = gi(L*g(w))
        assert np.linalg.norm(inv(w) - inv(target)) < 1e-6
print('(ii) antipodal fixed points; (iii) rotation iff |lam|=1, attraction otherwise: ok')
print('ALL CHECKS PASSED')
