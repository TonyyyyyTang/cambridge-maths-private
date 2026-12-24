"""Blind audit check, sheet 3 qx14: modes between perfectly conducting planes."""
import numpy as np
import sympy as sp

z, t = sp.symbols('z t', real=True)
a, c, w = sp.symbols('a c omega', positive=True)
n = sp.symbols('n', integer=True, positive=True)

# necessity: E_T'' + (w/c)^2 E_T = 0 with E_T(0)=E_T(a)=0; determinant of boundary conditions
P, S = sp.symbols('P S')
f = P*sp.cos(w*z/c) + S*sp.sin(w*z/c)
assert sp.simplify(f.diff(z, 2) + w**2*f/c**2) == 0
M = sp.Matrix([[f.subs(z, z0).expand().coeff(q) for q in (P, S)] for z0 in (0, a)])
assert sp.simplify(M.det() - sp.sin(w*a/c)) == 0
print('boundary determinant = sin(omega a/c): ok')

# sufficiency: general polarisation, real fields
C1, C2, d1, d2 = sp.symbols('C1 C2 d1 d2', real=True)
k = n*sp.pi/a; W = c*k
E = sp.Matrix([C1*sp.cos(W*t-d1), C2*sp.cos(W*t-d2), 0])*sp.sin(k*z)
B = sp.Matrix([C2*sp.sin(W*t-d2), -C1*sp.sin(W*t-d1), 0])*sp.cos(k*z)/c
curl = lambda V: sp.Matrix([-V[1].diff(z), V[0].diff(z), 0])
zero = sp.zeros(3, 1)
assert (curl(E) + B.diff(t)).applyfunc(sp.simplify) == zero
assert (curl(B) - E.diff(t)/c**2).applyfunc(sp.simplify) == zero
assert E[2].diff(z) == 0 and B[2].diff(z) == 0
for z0 in (0, a):
    assert E.subs(z, z0).applyfunc(sp.simplify) == zero and B[2] == 0
print('Maxwell equations and boundary conditions for every n: ok')

# decomposition into two travelling plane waves
tr = C1*(sp.sin(k*z-W*t+d1) + sp.sin(k*z+W*t-d1))/2
assert sp.simplify(sp.expand_trig(tr - E[0])) == 0
print('sum of two opposite plane waves: ok')

# independent numerical spectrum: Chebyshev discretisation, a=c=1
N = 40
xx = np.cos(np.pi*np.arange(N+1)/N)
cc = np.r_[2, np.ones(N-1), 2]*(-1)**np.arange(N+1)
D = np.outer(cc, 1/cc)/(xx[:, None]-xx[None, :]+np.eye(N+1))
D -= np.diag(D.sum(1))
D2 = (4*D@D)[1:-1, 1:-1]
om = np.sqrt(np.sort((-np.linalg.eigvals(D2)).real))[:6]
print('omega a/(pi c) =', np.round(om/np.pi, 8))
assert np.allclose(om/np.pi, np.arange(1, 7), atol=1e-8)
print('all passed')
