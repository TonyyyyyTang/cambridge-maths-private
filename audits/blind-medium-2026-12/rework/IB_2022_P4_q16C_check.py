"""Interfacial waves: determinant of the linear system and O(eps^2) residual in the exact interface conditions."""
import sympy as sp
r1, r2, g, k = sp.symbols('rho1 rho2 g k', positive=True); w = sp.symbols('omega')
M = sp.Matrix([[-k, 0, sp.I*w], [0, k, sp.I*w], [-sp.I*w*r1, sp.I*w*r2, g*(r1-r2)]])  # unknowns A,B,zeta0
W = sp.symbols('W'); sol = sp.solve(sp.factor(M.det()).expand().subs(w**2, W), W)
F = lambda s: (1-s)/(1+s)
assert len(sol) == 1 and sp.simplify(sol[0]-g*k*F(r1/r2)) == 0; print("det=0 gives omega^2 =", sp.factor(sol[0]))
x, z, t, E = sp.symbols('x z t epsilon', real=True)
for R1, R2 in ((1, 3), (3, 1), (0, 1)):        # stable, unstable, free surface
    G, K = sp.Integer(2), sp.Rational(3, 2); W2 = G*K*sp.Rational(R2-R1, R2+R1)
    if W2 > 0:
        s = sp.sqrt(W2); c, cd = sp.cos(K*x-s*t), s*sp.sin(K*x-s*t)
    else:
        s = sp.sqrt(-W2); c, cd = sp.cos(K*x)*sp.exp(s*t), s*sp.cos(K*x)*sp.exp(s*t)
    zeta = E*c; p1 = -E*cd/K*sp.exp(-K*z); p2 = E*cd/K*sp.exp(K*z)
    for p in (p1, p2): assert sp.simplify(p.diff(x, 2)+p.diff(z, 2)) == 0
    pr = lambda R, p: -R*(p.diff(t)+(p.diff(x)**2+p.diff(z)**2)/2+G*z)
    ex = [p1.diff(z)-zeta.diff(t)-p1.diff(x)*zeta.diff(x), p2.diff(z)-zeta.diff(t)-p2.diff(x)*zeta.diff(x), pr(R1, p1)-pr(R2, p2)]
    rat = []
    for q in ex:
        v = [abs(sp.N(q.subs(z, zeta).subs({x: sp.Rational(3,10), t: sp.Rational(7,10), E: e}), 40)) for e in (sp.Rational(1, 1000), sp.Rational(1, 2000))]
        rat.append(float(v[0]/v[1]))
    print((R1, R2), "residual ratios on halving eps:", [round(q, 3) for q in rat]); assert all(abs(q-4) < .1 for q in rat)
