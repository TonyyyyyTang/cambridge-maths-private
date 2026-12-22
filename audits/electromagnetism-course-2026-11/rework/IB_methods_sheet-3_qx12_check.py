"""Blind audit check: Euler-Lagrange equations of the relativistic charged particle, general potentials."""
import sympy as sp
t = sp.Symbol('t', real=True); m, c = sp.symbols('m_0 c', positive=True); q = sp.Symbol('q', real=True)
X = sp.symbols('x y z', real=True); V = sp.symbols('v1:4', real=True); W = sp.symbols('a1:4', real=True)
phi = sp.Function('phi')(*X, t); A = [sp.Function('A%d' % i)(*X, t) for i in range(3)]
gi = sp.sqrt(1 - sum(v**2 for v in V) / c**2)
L = -m * c**2 * gi - q * phi + q * sum(v * a for v, a in zip(V, A))
# total derivative along a path: x' = V, V' = W
D = lambda f: sp.diff(f, t) + sum(sp.diff(f, X[i]) * V[i] + sp.diff(f, V[i]) * W[i] for i in range(3))
E = [-sp.diff(phi, X[i]) - sp.diff(A[i], t) for i in range(3)]
B = [sp.diff(A[(i+2) % 3], X[(i+1) % 3]) - sp.diff(A[(i+1) % 3], X[(i+2) % 3]) for i in range(3)]
vB = sp.Matrix(V).cross(sp.Matrix(B))
for i in range(3):
    p = sp.diff(L, V[i])
    assert sp.simplify(p - (m * V[i] / gi + q * A[i])) == 0
    EL = D(p) - sp.diff(L, X[i])
    target = D(m * V[i] / gi) - q * (E[i] + vB[i])
    assert sp.simplify(sp.expand(EL - target)) == 0
print("PASS IB/methods/sheet-3/qx12: Euler-Lagrange equations equal d(m0 gamma v)/dt = q(E + v x B)")
