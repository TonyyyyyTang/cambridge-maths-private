import math
import sympy as sp

x, y = sp.symbols('x y', real=True)
u = sp.symbols('u', real=True, nonzero=True)
phi = u*sp.sin(1/u)
dphi = sp.sin(1/u) - sp.cos(1/u)/u
assert sp.simplify(sp.diff(phi, u) - dphi) == 0

# chain-rule gradients away from the exceptional sets
for s in (x**2 - y**2, x**2 + y**2):
    G = phi.subs(u, s)
    for v in (x, y):
        assert sp.simplify(sp.diff(G, v) - dphi.subs(u, s)*sp.diff(s, v)) == 0

def f(w): return w*math.sin(1/w) if w != 0 else 0.0
def g1(a, b): return f((a-b)*(a+b))
def g2(a, b): return f(a*a+b*b)

# differentiable at 0 with derivative 0: |g_i(h)|/|h| <= |h|
for r in (1e-1, 1e-2, 1e-3, 1e-4):
    for k in range(720):
        t = 2*math.pi*k/720
        h = (r*math.cos(t), r*math.sin(t))
        assert abs(g1(*h))/r <= r*(1+1e-12)
        assert abs(g2(*h))/r <= r*(1+1e-12)

# at (a, s a), a != 0: x-difference quotients have two different limits, 2a and 0
for a in (0.3, -0.7, 2.0, -5.0):
    for s in (1, -1):
        for N in (10**3, 10**4, 10**5):
            for w, lim in ((1/(math.pi/2+2*math.pi*N), 2*a), (1/(math.pi*N), 0.0)):
                h = w/(a + math.copysign(math.sqrt(a*a+w), a))   # root of 2ah+h^2=w
                assert abs(2*a*h+h*h-w) < 1e-12*abs(w)
                assert abs((f(w) - g1(a, s*a))/h - lim) < 10/N*(1+abs(1/a)+abs(a))

# total differentiability at sample good points of g1, g2: error/|h| -> 0
for g, sgn, pts in ((g1, -1, [(1.0, .5), (.2, -.6), (0., 1.)]), (g2, 1, [(1.0, 1.0), (.3, -.3), (0., .5)])):
    for (a, b) in pts:
        w = a*a+sgn*b*b
        d = math.sin(1/w)-math.cos(1/w)/w
        gx, gy = 2*a*d, 2*sgn*b*d
        errs = []
        for r in (1e-3, 1e-4, 1e-5):
            errs.append(max(abs(g(a+r*math.cos(t), b+r*math.sin(t))-g(a, b)-r*(gx*math.cos(t)+gy*math.sin(t)))/r
                            for t in [2*math.pi*k/40 for k in range(40)]))
        assert errs[1] < .2*errs[0] and errs[2] < .2*errs[1]
print("PASS: gradients, differentiability at 0, and failure of g1 at (a,+-a), a != 0")
