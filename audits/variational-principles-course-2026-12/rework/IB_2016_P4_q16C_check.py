"""Blind audit check for IB/2016/P4/q16C (minimum-energy fish)."""
import sympy as sp

t, T, L, a, b, lam = sp.symbols('t T L a b lambda', positive=True)
V = sp.Function('V')

# (a) Euler-Lagrange for F = a V^2 + b V'^2 - lam V
F = a*V(t)**2 + b*V(t).diff(t)**2 - lam*V(t)
EL = sp.euler_equations(F, V(t), t)[0]
print("(a) EL:", sp.simplify(EL))
assert sp.simplify(EL.lhs - (2*a*V(t) - 2*b*V(t).diff(t, 2) - lam)) == 0

# (b) a,b != 0, V(0)=0, V'(0)=0, int V = L
k = sp.sqrt(a/b)
A, B, mu = sp.symbols('A B mu')
Vg = mu + A*sp.cosh(k*t) + B*sp.sinh(k*t)          # mu = lam/(2a)
assert sp.simplify(2*b*Vg.diff(t, 2) - 2*a*Vg + 2*a*mu) == 0
sol = sp.solve([Vg.subs(t, 0), Vg.diff(t).subs(t, 0),
                sp.integrate(Vg, (t, 0, T)) - L], [A, B, mu], dict=True)[0]
Vb = sp.simplify(Vg.subs(sol))
claim = k*L*(sp.cosh(k*t) - 1)/(sp.sinh(k*T) - k*T)
print("(b) V(t) =", Vb)
assert sp.simplify(Vb - claim) == 0
print("    matches k L (cosh kt - 1)/(sinh kT - kT), k = sqrt(a/b); lambda = 2a*mu =",
      sp.simplify(2*a*sol[mu]))
# numeric spot check of constraint
vals = {a: 2, b: 3, T: 1.7, L: 5}
print("    numeric int V =", sp.N(sp.integrate(claim.subs(vals), (t, 0, 1.7))))

# (c) a = 0: V = alpha t^2 + beta t
al, be = sp.symbols('alpha beta')
Vq = al*t**2 + be*t
assert sp.diff(Vq, t, 2) - 2*al == 0
cons = sp.integrate(Vq, (t, 0, T)) - L
E = lambda v: sp.simplify(b*sp.integrate(sp.diff(v, t)**2, (t, 0, T)))
cases = {
    '(1) V\'(0)=0': Vq.diff(t).subs(t, 0),
    '(2) V(T)=0': Vq.subs(t, T),
    '(3) V\'(T)=0': Vq.diff(t).subs(t, T),
}
res = {}
for name, bc in cases.items():
    s = sp.solve([cons, bc], [al, be], dict=True)[0]
    v = sp.factor(Vq.subs(s))
    res[name] = E(v)
    print(f"(c) {name}: V = {v},  cost = {res[name]}")
assert res["(1) V'(0)=0"] == 12*b*L**2/T**3
assert res['(2) V(T)=0'] == 12*b*L**2/T**3
assert res["(3) V'(T)=0"] == 3*b*L**2/T**3

# global optimality of (3) among V(0)=0, int V = L: perturbation eta with eta(0)=0, int eta=0
# E[V3+eta]-E[V3] = b int eta'^2 + 2b[V3' eta]_0^T - lam int eta, with V3'(T)=0 -> = b int eta'^2.
V3 = sp.Rational(3, 2)*L*(2*T*t - t**2)/T**3
cs = sp.symbols('c1:5')
eta = sum(ci*t**(i+1) for i, ci in enumerate(cs))
eta = eta - sp.integrate(eta, (t, 0, T))/sp.integrate(t**5, (t, 0, T))*t**5   # enforce int eta = 0
diff = sp.expand(E(V3 + eta) - E(V3) - b*sp.integrate(sp.diff(eta, t)**2, (t, 0, T)))
print("(c) E[V3+eta]-E[V3]-b*int eta'^2 =", sp.simplify(diff))
assert sp.simplify(diff) == 0
print("ALL CHECKS PASSED")
