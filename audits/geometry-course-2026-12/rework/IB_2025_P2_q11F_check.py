"""Independent audit checks for IB/2025/P2/q11F."""
import itertools, sympy as sp
S3 = sp.sqrt(3); H = sp.Rational(1, 2)

# --- hexagon: vertices from leftmost, clockwise, side length 1
P = [sp.Matrix(v) for v in [(-1, 0), (-H, S3/2), (H, S3/2), (1, 0), (H, -S3/2), (-H, -S3/2)]]
# printed arrows: (tail, head) pairs
sides = {'a': ((0, 1), (4, 3)), 'b': ((1, 2), (5, 4)), 'c': ((2, 3), (0, 5))}
trans = {}
for s, ((t1, h1), (t2, h2)) in sides.items():
    d1, d2 = P[t2]-P[t1], P[h2]-P[h1]
    assert sp.simplify(d1-d2) == sp.zeros(2, 1)      # identification is a translation
    trans[s] = d1
print('translations', {k: tuple(v) for k, v in trans.items()})
par = list(range(6))
def find(i):
    while par[i] != i: i = par[i]
    return i
for pr in sides.values():
    (t1, h1), (t2, h2) = pr
    par[find(t1)] = find(t2); par[find(h1)] = find(h2)
cl = {}
for i in range(6): cl.setdefault(find(i), []).append(i)
print('vertex classes', sorted(cl.values()), 'chi =', len(cl)-3+1)
assert len(cl) == 2 and all(len(c)*sp.Rational(2, 3) == 2 for c in cl.values())
u, v = trans['a'], -trans['b']
assert sp.simplify(trans['c'] + u + v) == sp.zeros(2, 1)
m, n = sp.symbols('m n', integer=True)
q = sp.expand((m*u+n*v).dot(m*u+n*v)); print('|mu+nv|^2 =', q)
assert sp.expand(q-3*(m**2-m*n+n**2)) == 0
short = [(i, j) for i, j in itertools.product(range(-6, 7), repeat=2) if 0 < q.subs({m: i, n: j}) <= 4]
print('nonzero lattice vectors of length<=2:', short); assert len(short) == 6
# each hexagon edge is {x.w = 3/2} for one of the six
for i in range(6):
    A, B = P[i], P[(i+1) % 6]
    assert sum(1 for (a, b) in short if sp.simplify((a*u+b*v).dot(A)-sp.Rational(3, 2)) == 0
               and sp.simplify((a*u+b*v).dot(B)-sp.Rational(3, 2)) == 0) == 1
for w in short:
    assert max(sp.simplify((w[0]*u+w[1]*v).dot(p)) for p in P) == sp.Rational(3, 2)
print('edges are the lines x.w=3/2: ok')

# --- cone: first fundamental form of (r,t)->(r cos(kt), r sin(kt), r)/sqrt2, k=sqrt2
r = sp.symbols('r', positive=True); t = sp.symbols('t', real=True); k = sp.sqrt(2)
X = sp.Matrix([r*sp.cos(k*t), r*sp.sin(k*t), r])/k
Xr, Xt = X.diff(r), X.diff(t)
F = [sp.simplify(a.dot(b)) for a, b in ((Xr, Xr), (Xr, Xt), (Xt, Xt))]
print('E,F,G =', F); assert F == [1, 0, r**2]
assert sp.simplify(X[0]**2+X[1]**2-X[2]**2) == 0
# image of the straight line x=d: acceleration is normal to the cone
s = sp.symbols('s', real=True); d = sp.symbols('d', positive=True)
g = X.subs({r: sp.sqrt(d**2+s**2), t: sp.atan(s/d)}, simultaneous=True)
acc = g.diff(s, 2); sub = {d: sp.Rational(7, 5), s: sp.Rational(3, 4)}
for T in (Xr, Xt):
    TT = T.subs({r: sp.sqrt(d**2+s**2), t: sp.atan(s/d)}, simultaneous=True)
    assert abs(sp.N(acc.dot(TT).subs(sub), 30)) < 1e-25
print('image of a line is a unit-speed geodesic:', sp.N(g.diff(s).dot(g.diff(s)).subs(sub), 15))
# seam: theta and theta+2pi give different points
p0, p1 = X.subs({r: 1, t: 0}), X.subs({r: 1, t: 2*sp.pi})
print('gap between theta=0 and theta=2pi images (r=1):', sp.N((p1-p0).norm(), 8)); assert (p1-p0).norm().evalf() > 0.1
print('cone angle/pi =', sp.simplify(2*sp.pi/k/sp.pi))
print('ALL CHECKS PASSED')
