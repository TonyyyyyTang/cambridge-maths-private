"""Blind audit check: field tensor, Maxwell equations, stress tensor, null energy condition."""
import random
import sympy as sp
from sympy import LeviCivita as eps, Rational as Q

t, x, y, z = sp.symbols('t x y z', real=True)
c, mu0 = sp.symbols('c mu_0', positive=True)
X = [x, y, z]
Phi, chi = (sp.Function(n)(t, x, y, z) for n in ('Phi', 'chi'))
A = [sp.Function('A%d' % i)(t, x, y, z) for i in range(3)]
eta = sp.diag(-1, 1, 1, 1)
d = lambda m, f: sp.diff(f, t) / c if m == 0 else sp.diff(f, X[m - 1])
field = lambda a: sp.Matrix(4, 4, lambda m, n: d(m, a[n]) - d(n, a[m]))
curl = lambda v: [sum(eps(i, j, k) * sp.diff(v[k], X[j]) for j in range(3) for k in range(3)) for i in range(3)]
zero = lambda e: sp.simplify(sp.expand(e)) == 0

Al = [-Phi / c] + A
F = field(Al)
# gauge invariance, and the 3-dimensional form Phi -> Phi - chi_t, A -> A + grad chi
F2 = field([Al[m] + d(m, chi) for m in range(4)])
assert all(zero(e) for e in (F2 - F))
assert zero(-(Phi - sp.diff(chi, t)) / c - (Al[0] + d(0, chi)))

E = [-sp.diff(Phi, X[i]) - sp.diff(A[i], t) for i in range(3)]
B = curl(A)
def Fmat(E, B):
    return sp.Matrix([[0, -E[0]/c, -E[1]/c, -E[2]/c], [E[0]/c, 0, B[2], -B[1]],
                      [E[1]/c, -B[2], 0, B[0]], [E[2]/c, B[1], -B[0], 0]])
assert all(zero(e) for e in F - Fmat(E, B))

# Bianchi identity holds for the potentials; for generic E, B it is div B and Faraday
for l in range(4):
    for m in range(4):
        for n in range(4):
            assert zero(d(l, F[m, n]) + d(m, F[n, l]) + d(n, F[l, m]))
Eg = [sp.Function('E%d' % i)(t, x, y, z) for i in range(3)]
Bg = [sp.Function('B%d' % i)(t, x, y, z) for i in range(3)]
G = Fmat(Eg, Bg)
bian = lambda l, m, n: d(l, G[m, n]) + d(m, G[n, l]) + d(n, G[l, m])
assert zero(bian(1, 2, 3) - sum(sp.diff(Bg[i], X[i]) for i in range(3)))
for (i, j, k) in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
    assert zero(c * bian(0, i, j) - (sp.diff(Bg[k-1], t) + curl(Eg)[k-1]))

# d_nu F^{mu nu} = mu0 j^mu with j = (c rho, J)
Gu = eta * G * eta
div = [sum(d(n, Gu[m, n]) for n in range(4)) for m in range(4)]
assert zero(div[0] - sum(sp.diff(Eg[i], X[i]) for i in range(3)) / c)
for i in range(3):
    assert zero(div[i+1] - (curl(Bg)[i] - sp.diff(Eg[i], t) / c**2))
eps0 = 1 / (mu0 * c**2)
rho = sp.Symbol('rho')
assert zero(c * mu0 * c * rho - rho / eps0)

# T^{00}, trace, and the null contraction with constant symbols
e = sp.symbols('e1:4', real=True); b = sp.symbols('b1:4', real=True); w = sp.Symbol('omega', real=True)
f = Fmat(e, b); fu = eta * f * eta
inv = sum(fu[r, s] * f[r, s] for r in range(4) for s in range(4))
assert zero(inv - 2 * (sum(u**2 for u in b) - sum(u**2 for u in e) / c**2))
T = (fu * eta * fu.T - Q(1, 4) * eta * inv) / mu0
assert zero(T[0, 0] - (eps0 * sum(u**2 for u in e) + sum(u**2 for u in b) / mu0) / 2)
assert zero(sum(eta[m, m] * T[m, m] for m in range(4)))
k = sp.Matrix([-w, 0, 0, w])
val = (k.T * T * k)[0]
assert zero(val - w**2 / mu0 * ((e[0]/c - b[1])**2 + (e[1]/c + b[0])**2))
# any direction of k, either sign of omega
n = sp.symbols('n1:4', real=True)
rng = random.Random(1)
trip = [(Q(1, 3), Q(2, 3), Q(2, 3)), (Q(2, 7), Q(-3, 7), Q(6, 7)), (0, 0, -1), (Q(-3, 5), Q(4, 5), 0)]
for _ in range(200):
    nn = rng.choice(trip); ww = rng.choice([-2, -1, 1, 3])
    kk = sp.Matrix([-ww] + [ww * q for q in nn])
    assert (kk.T * eta * kk)[0] == 0
    s = {c: 2, mu0: 3, **{u: rng.randint(-5, 5) for u in e + b}}
    v = (kk.T * T.subs(s) * kk)[0]
    ev, bv = sp.Matrix([u.subs(s) for u in e]), sp.Matrix([u.subs(s) for u in b]); N = sp.Matrix(nn)
    perp = ev / 2 - N * (N.dot(ev) / 2) + N.cross(bv)
    assert v == Q(ww**2, 3) * perp.dot(perp) and v >= 0
print("PASS IB/2024/P2/q16C: gauge invariance, F components, Bianchi, sources, T00, T kk >= 0")
