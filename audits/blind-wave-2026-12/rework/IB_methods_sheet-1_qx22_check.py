import sympy as sp
from mpmath import mp, mpf, quad, quadosc, cos, sin, pi, inf, sinc
mp.dps = 20
# transform of f and f', computed directly from the definition
k = sp.symbols('k', real=True); x = sp.symbols('x', real=True)
for kv in (sp.Rational(1,3), sp.Rational(5,2), 4):
    fh = sp.integrate(sp.cos(x)*sp.cos(kv*x), (x,-sp.pi/2,sp.pi/2))      # even part only survives
    dh = sp.integrate(-sp.sin(x)*(-sp.I)*sp.sin(kv*x), (x,-sp.pi/2,sp.pi/2))  # odd part only survives
    assert abs(sp.N(fh - 2*sp.cos(sp.pi*kv/2)/(1-kv**2))) < 1e-12
    assert abs(sp.N(dh - sp.I*kv*fh)) < 1e-12
c = pi**2/4
def total(num):
    w = lambda t: num(t)/(c-t*t)**2
    # near t=pi/2 use cos t/(pi/2-t) = sinc(pi/2-t) (exact) to avoid 0/0 cancellation
    near = lambda t: num(t)*sinc(pi/2-t)**2/(pi/2+t)**2
    T = 10*pi
    pts = [0, 1, pi/2] + [pi*j/2 for j in range(2, 21)]
    a = quad(near, pts)
    return a + quad(lambda t: w(t)/2, [T, 10*T, inf]) + quadosc(lambda s: w(T+s)*cos(2*s)/2, [0, inf], omega=2)  # T = 10 pi, shifted so quadosc starts at 0
assert abs(cos(mpf(1))**2/(c-1)**2 - sinc(pi/2-1)**2/(pi/2+1)**2) < 1e-18
A = total(lambda t: t*t); B = total(lambda t: c)
print('t^2 integral     ', A); print('pi^2/4 integral  ', B); print('pi/4             ', pi/4)
assert abs(A-pi/4) < 1e-10 and abs(B-pi/4) < 1e-10
print('PASS')
