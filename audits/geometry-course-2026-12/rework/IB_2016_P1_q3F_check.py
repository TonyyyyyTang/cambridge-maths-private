"""Auditor's checks for IB/2016/P1/q3F."""
import cmath, math, random
import sympy as sp
from scipy.integrate import dblquad, quad

r, s, rho = sp.symbols('r s rho', positive=True)
# (c) derivative of 2 artanh r is the radial density, and it vanishes at 0
F = sp.log((1+r)/(1-r))
assert sp.simplify(sp.diff(F, r) - 2/(1-r**2)) == 0 and F.subs(r, 0) == 0
print('(c) d/dr log((1+r)/(1-r)) = 2/(1-r^2), zero at r=0: ok')
# (d) antiderivative and closed form
G = 2/(1-r**2)
assert sp.simplify(sp.diff(G, r) - 4*r/(1-r**2)**2) == 0
A = 2*sp.pi*(G - 2)
val = A.subs(r, sp.tanh(rho/2))
assert sp.simplify((val - 4*sp.pi*sp.sinh(rho/2)**2).rewrite(sp.exp)) == 0
assert sp.simplify((val - 2*sp.pi*(sp.cosh(rho)-1)).rewrite(sp.exp)) == 0
print('(d) area = 4 pi sinh^2(rho/2) = 2 pi (cosh rho - 1): ok')
# (b) isometry: |f'|/(1-|f|^2) = 1/(1-|z|^2) at random points
random.seed(1)
worst = 0
for _ in range(2000):
    a = 0.97*math.sqrt(random.random())*cmath.exp(2j*math.pi*random.random())
    z = 0.97*math.sqrt(random.random())*cmath.exp(2j*math.pi*random.random())
    f = (z-a)/(1-a.conjugate()*z)
    df = (1-abs(a)**2)/(1-a.conjugate()*z)**2
    worst = max(worst, abs(abs(df)/(1-abs(f)**2)*(1-abs(z)**2) - 1))
    assert abs(f) < 1
    assert abs((f+a)/(1+a.conjugate()*f) - z) < 1e-9
assert worst < 1e-9
print('(b) isometry identity and inverse at 2000 random pairs, worst rel. error %.1e' % worst)
# (d) direct integration over an off-centre hyperbolic disc
for a, R in ((0.5, 0.8), (0.3, 1.5), (0.7, 1.0)):
    t = math.tanh(R/2)
    lo, hi = (a-t)/(1-a*t), (a+t)/(1+a*t)   # diameter on the real axis
    c, e = (lo+hi)/2, (hi-lo)/2             # Euclidean centre and radius
    num, _ = dblquad(lambda u, th: 4*u/(1-((c+u*math.cos(th))**2+(u*math.sin(th))**2))**2,
                     0, 2*math.pi, 0, e)
    ex = 4*math.pi*math.sinh(R/2)**2
    assert abs(num-ex) < 1e-6*ex
    print('(d) a=%.1f rho=%.1f: numeric %.8f exact %.8f' % (a, R, num, ex))
print('ALL OK')
