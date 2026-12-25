"""Work from E, v x B and the element force; compare with the flux rule and the printed equation."""
import sympy as sp
t, s, x, y = sp.symbols('t s x y'); l, R, M = sp.symbols('ell R M', positive=True)
X = sp.Function('X')(t); B = sp.Function('B')(t)
# emf = -int dB/dt dA (transformer) + line integral of v x B on the moving wire, traversed in +y
trans = -sp.integrate(sp.integrate(B.diff(t), (x, 0, X)), (y, -l, l))
v, Bv = sp.Matrix([X.diff(t), 0, 0]), sp.Matrix([0, 0, B])
motional = sp.integrate(v.cross(Bv).dot(sp.Matrix([0, 1, 0])), (y, -l, l))
emf = trans+motional
assert sp.simplify(emf+sp.diff(2*l*X*B, t)) == 0
length = sum([2*l, X, 2*l, X])                       # base, arm, moving wire, arm
I = emf/(R*length)
F = I*sp.integrate(1, (y, -l, l))*sp.Matrix([0, 1, 0]).cross(Bv)
acc = F[0]/(2*l*M)
printed = -B/(R*(X+2*l))*sp.diff(X*l*B, t)/M
assert sp.simplify(acc-printed) == 0
print("emf =", sp.factor(emf), "; X'' agrees with the printed equation")
# energy balance: force power + Joule loss = emf from dB/dt times I (zero for constant B)
assert sp.simplify(F[0]*X.diff(t)+I**2*R*length-I*trans) == 0
print("energy balance F.v + I^2 R_tot = I * emf_(dB/dt): ok")
