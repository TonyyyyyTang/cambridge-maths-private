"""Blind audit check: IB/2013/P4/q3F."""
import sympy as sp, numpy as np
x, y = sp.symbols('x y', real=True)
h = sp.Function('h')(x, y)
X = sp.Matrix([x, y])
F = sp.Matrix([sp.cos(h), sp.sin(h)])
J = F.jacobian(X)
assert sp.simplify(J.det()) == 0
assert sp.simplify(F.T*J) == sp.zeros(1, 2)
# a map onto part of the circle not written through an angle
u = x**3 - 2*x*y + y
F2 = sp.Matrix([(1 - u**2)/(1 + u**2), 2*u/(1 + u**2)])
J2 = F2.jacobian(X)
assert sp.simplify(F2.dot(F2) - 1) == 0 and sp.simplify(J2.det()) == 0
assert sp.simplify(F2.T*J2) == sp.zeros(1, 2) and J2 != sp.zeros(2, 2)
# control: leaving the circle destroys the conclusion
F3 = (1 + x)*sp.Matrix([sp.cos(y), sp.sin(y)])
assert sp.simplify(F3.jacobian(X).det()) != 0
# chain rule on F: R^2->R^3, G: R^3->R^2, symbolically and with an o(|h|) remainder test
a, b, c = sp.symbols('a b c', real=True)
P = sp.Matrix([x*y, sp.sin(x) + y**2, sp.exp(x - y)])
Q = sp.Matrix([a*b + c, sp.cos(a) - b*c**2])
sub = dict(zip((a, b, c), P))
DG, DP = Q.jacobian([a, b, c]).subs(sub), P.jacobian(X)
comp = Q.subs(sub)
assert sp.simplify(comp.jacobian(X) - DG*DP) == sp.zeros(2, 2)
cf = sp.lambdify((x, y), comp); L = np.array((DG*DP).subs({x: .3, y: -.7}).evalf(), float)
dirn = np.array([.6, .8]); rat = []
for s in (1e-1, 1e-2, 1e-3):
    k = s*dirn
    r = (cf(.3 + k[0], -.7 + k[1]) - cf(.3, -.7)).ravel() - L@k
    rat.append(np.linalg.norm(r)/s)
assert rat[0] > 5*rat[1] > 25*rat[2]
print("PASS: chain rule verified on an example; F^T DF = 0 and det DF = 0 for circle-valued maps; control map has det != 0")
