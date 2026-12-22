import mpmath as mp, sympy as sp
mp.mp.dps = 40
V = lambda *v: mp.matrix(v)
dot = lambda u, v: sum(u[i]*v[i] for i in range(3))
norm = lambda u: mp.sqrt(dot(u, u))
bracket = lambda p1, p2, r: dot(p1, p2)/norm(r)**3-3*dot(p1, r)*dot(p2, r)/norm(r)**5

# units 1/(4 pi eps0) = 1. Potential of the pair (Q at 0, -Q at -d)
d, x = V('0.3', '0.8', '0.5'), V('1.1', '0.7', '-0.4')
errs = []
for L in (10**3, 10**4):
    X = x*L; exact = 1/norm(X)-1/norm(X+d)
    errs.append(abs(exact/(dot(d, X)/norm(X)**3)-1))
assert errs[1] < 1e-3 and 9 < errs[0]/errs[1] < 11

# mutual energy of two finite dipoles from Coulomb's law: is it bracket or bracket/2 ?
d2 = V('-0.4', '0.6', '0.1'); L = 10**5; r = x*L
U = 1/norm(r)-1/norm(r-d2)-1/norm(r+d)+1/norm(r-d2+d)
ratio = U/bracket(d, d2, r)
assert abs(ratio-1) < 1e-3                       # true coefficient is 1/(4 pi eps0), not 1/(8 pi eps0)
print("Coulomb energy / bracket =", mp.nstr(ratio, 8), "(printed formula would need 0.5)")

# lattice p(i,j) = p((-1)^j cos, (-1)^i sin), read from the figure
th = sp.symbols('theta', real=True); a, p = sp.symbols('a p', positive=True)
P = lambda i, j: p*sp.Matrix([(-1)**j*sp.cos(th), (-1)**i*sp.sin(th)])
for i in (0, 1):
    for j in (0, 1):
        tot = 0
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            r = a*sp.Matrix([di, dj]); u, v = P(i, j), P(i+di, j+dj)
            tot += u.dot(v)/a**3-3*u.dot(r)*v.dot(r)/a**5
        assert sp.simplify(tot+6*p**2/a**3) == 0
print("PASS IB_2020_P1_q16D: neighbour sum of brackets = -6 p^2/a^3, independent of theta, at all four site types")
