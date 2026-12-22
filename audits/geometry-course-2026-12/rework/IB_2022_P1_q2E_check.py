"""Blind audit checks for IB/2022/P1/q2E (Claude Opus 5.6 fresh auditor)."""
import sympy as sp
t, a, b = sp.symbols('t a b', real=True)
g = sp.Matrix([sp.cos(a*t), sp.sin(a*t), b*t])
n = sp.Matrix([g[0], g[1], 0])                       # unit normal of x^2+y^2=1
assert sp.simplify(g[0]**2 + g[1]**2 - 1) == 0
assert g.subs(t, 0) == sp.Matrix([1, 0, 0])
assert g.diff(t).subs(t, 0) == sp.Matrix([0, a, b])   # every tangent vector at (1,0,0)
assert (g.diff(t, 2) + a**2*n).applyfunc(sp.simplify) == sp.zeros(3, 1)
print("cylinder: gamma''=-a^2 n, passes through (1,0,0), initial velocity (0,a,b): ok")

# metric (dx^2+dy^2)/(x^2+y^2) is the pullback of the cylinder metric under
# F(x,y)=(x/r, y/r, log r)
x, y = sp.symbols('x y', positive=True)
r = sp.sqrt(x**2 + y**2)
J = sp.Matrix([x/r, y/r, sp.log(r)]).jacobian([x, y])
assert (J.T*J - sp.eye(2)/(x**2+y**2)).applyfunc(sp.simplify) == sp.zeros(2)
print("pullback metric = (dx^2+dy^2)/(x^2+y^2): ok")

# independent check by the geodesic ODEs of that metric (Christoffel symbols),
# along r=c e^{b t}, theta=a t + d
X = [x, y]; G = sp.eye(2)/(x**2+y**2); Gi = G.inv()
Gam = lambda k, i, j: sum(Gi[k, l]*(G[l, i].diff(X[j]) + G[l, j].diff(X[i]) - G[i, j].diff(X[l])) for l in range(2))/2
c, d = sp.symbols('c d', positive=True)
cur = [c*sp.exp(b*t)*sp.cos(a*t+d), c*sp.exp(b*t)*sp.sin(a*t+d)]
for k in range(2):
    e = cur[k].diff(t, 2) + sum(Gam(k, i, j).subs({x: cur[0], y: cur[1]}, simultaneous=True)*cur[i].diff(t)*cur[j].diff(t)
                                for i in range(2) for j in range(2))
    assert sp.simplify(e) == 0
print("r=c e^{bt}, theta=at+d solves the geodesic ODEs (closed iff b=0): ok")
