"""Audit check qx21: transforms of t^(-1/2), t^(1/2) and inversion by keyhole contour."""
from mpmath import mp, quad, exp, sqrt, inf, mpf, mpc, pi, cos, sin, power
mp.dps = 25
F1 = lambda s: sqrt(pi)*power(s, mpf(-1)/2)
F2 = lambda s: sqrt(pi)/2*power(s, mpf(-3)/2)
for s in (mpf('0.7'), mpf(3), mpc(1, 2), mpc('0.5', -3)):
    # t = x^2 removes the singularity
    a = quad(lambda x: 2*exp(-s*x*x), [0, 1, 3, 6, 12]); b = quad(lambda x: 2*x*x*exp(-s*x*x), [0, 1, 3, 6, 12])
    assert abs(a-F1(s)) < 1e-15 and abs(b-F2(s)) < 1e-15
print('forward transforms ok (real and complex s, principal branch)')
def seg(g, a, b, n=40):
    pts = [a+(b-a)*mpf(k)/n for k in range(n+1)]
    return quad(g, pts)
c, R, eps, T = mpf(1), mpf(60), mpf('0.01'), mpf('1.3')
j = mpc(0, 1)
for name, F, target in (('t^-1/2', F1, T**(-mpf(1)/2)), ('t^1/2', F2, sqrt(T))):
    g = lambda s: exp(s*T)*F(s)
    al = mp.acos(c/R)
    brom = seg(lambda y: g(c+j*y)*j, -R*sin(al), R*sin(al))
    arc = lambda a, b: seg(lambda th: g(R*exp(j*th))*j*R*exp(j*th), a, b)
    up, lo = arc(al, pi), arc(-pi, -al)
    ph = {'t^-1/2': (-j, j), 't^1/2': (j, -j)}[name]  # s^{-1/2}, s^{-3/2} phases above/below the cut
    k = {'t^-1/2': (sqrt(pi), mpf(1)/2), 't^1/2': (sqrt(pi)/2, mpf(3)/2)}[name]
    I = quad(lambda r: exp(-r*T)*k[0]*r**(-k[1]), [eps, .03, .1, .3, 1, 3, 10, 30, R])
    top, bot = ph[0]*I, -ph[1]*I
    circ = quad(lambda th: g(eps*exp(j*th))*j*eps*exp(j*th), [pi, 0, -pi])
    tot = brom+up+top+circ+bot+lo
    print(name, '| closed contour sum', mp.nstr(abs(tot), 3), '| -(cut+circle)/(2 pi i) =', mp.nstr((-(top+bot+circ)/(2*pi*j)).real, 10), '| target', mp.nstr(target, 10), '| arcs', mp.nstr(abs(up)+abs(lo), 3))
    assert abs(tot) < 1e-10
    # shrink eps: cut + circle -> -2 pi i f(t)
    e = mpf(10)**-8
    I = quad(lambda r: exp(-r*T)*k[0]*r**(-k[1]), [mpf(10)**q for q in range(-8, 2)]+[60])
    circ = quad(lambda th: g(e*exp(j*th))*j*e*exp(j*th), [pi, 0, -pi])
    v = -(ph[0]*I-ph[1]*I+circ)/(2*pi*j)
    print('   eps=1e-8:', mp.nstr(v, 10), '| circle alone', mp.nstr(circ, 5))
    assert abs(v-target) < 1e-3
print('ALL CHECKS PASS')
