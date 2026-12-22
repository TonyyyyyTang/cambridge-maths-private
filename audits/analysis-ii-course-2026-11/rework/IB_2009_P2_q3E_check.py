import sympy as sp, mpmath as mp, random
x, t = sp.symbols('x t', real=True)
g = sp.exp(-sp.exp(-x))
assert sp.simplify(sp.diff(g, x) - sp.exp(-x)*sp.exp(-sp.exp(-x))) == 0
h = t*sp.exp(-t)
assert sp.solve(sp.diff(h, t), t) == [1]
assert h.subs(t, 1) == sp.exp(-1) and sp.diff(h, t, 2).subs(t, 1) < 0
assert sp.limit(h, t, 0, '+') == 0 and sp.limit(h, t, sp.oo) == 0
mp.mp.dps = 30
G = lambda u: mp.exp(-mp.exp(-u))
random.seed(1)
for _ in range(3000):
    a, b = random.uniform(-6, 30), random.uniform(-6, 30)
    assert abs(G(a)-G(b)) <= abs(a-b)/mp.e + mp.mpf(10)**-25
c = mp.lambertw(1).real
for s in (-3, 0, 10):          # iterates of g converge to the fixed point of f
    y = mp.mpf(s)
    for _ in range(80): y = G(y)
    assert abs(y-c) < mp.mpf(10)**-25
assert abs(c-mp.exp(-c)) < mp.mpf(10)**-25
assert abs(mp.exp(1)-1) > 1    # |f(-1)-f(0)| > |(-1)-0|: f itself is no contraction on R
print("fixed point", mp.nstr(c, 12), "sup g' = 1/e")
print("PASS IB/2009/P2/q3E")
