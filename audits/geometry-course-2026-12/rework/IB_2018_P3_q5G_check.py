"""Blind audit checks, IB/2018/P3/q5G."""
import math, random
import sympy as sp

# Symbolic: circle centre p, radius r, p^2 = 1 + r^2 meets |z| = s at cos(angle) = (s^2+1)/(2ps)
p, s, c = sp.symbols('p s c', positive=True)
sol = sp.solve(sp.Eq(s**2 - 2*p*s*c + p**2, p**2 - 1), c)
assert len(sol) == 1 and sp.simplify(sol[0] - (s**2 + 1)/(2*p*s)) == 0
assert sp.simplify(sol[0].subs(s, 1) - 1/p) == 0
k = sp.symbols('k', positive=True)
assert sp.simplify(sol[0].subs(s, k) - (1/p)*(k + 1/k)/2) == 0
# Symbolic: |e^{it}-i|^2/|e^{it}+i|^2 = (1-sin t)/(1+sin t)
t = sp.symbols('t', real=True)
num = sp.expand(sp.cos(t)**2 + (sp.sin(t) - 1)**2)
den = sp.expand(sp.cos(t)**2 + (sp.sin(t) + 1)**2)
assert sp.simplify(num/den - (1 - sp.sin(t))/(1 + sp.sin(t))) == 0
print("symbolic identities: ok")

def rho(z, w): return 2*math.atanh(abs((z - w)/(z - w.conjugate())))
def direction(z, w):
    """unit tangent at z of the geodesic towards w (send z to 0 in the disc; the map's derivative at z is -i/(2 Im z))"""
    q = (w - z)/(w - z.conjugate())
    v = q*1j
    return v/abs(v)
def ang(z, a, b):
    u, v = direction(z, a), direction(z, b)
    return math.acos(max(-1, min(1, (u*v.conjugate()).real)))

random.seed(2018); n = 0; mind = 9; maxA = 0
while n < 5000:
    kk = math.exp(random.uniform(-2, 2)); beta = random.uniform(0.05, math.pi/2 - 0.02)
    ca = math.cos(beta)*(kk + 1/kk)/2
    if ca >= 0.999 or abs(kk - 1) < 1e-2: continue      # no finite vertex A / degenerate
    al = math.acos(ca)
    A = kk*complex(math.cos(al), math.sin(al)); B = complex(math.cos(beta), math.sin(beta)); C = 1j; D = 1j*kk
    for (v, a, b) in ((B, A, C), (C, B, D), (D, C, A)):
        assert abs(ang(v, a, b) - math.pi/2) < 1e-6
    AD, BC, CD = rho(A, D), rho(B, C), rho(C, D)
    assert AD > BC
    assert abs(math.tanh(AD) - math.cosh(CD)*math.tanh(BC)) < 1e-9
    maxA = max(maxA, ang(A, B, D)); mind = min(mind, AD - BC); n += 1
assert maxA < math.pi/2
print(f"{n} random quadrilaterals: right angles at B, C, D verified; AD > BC always; min(AD-BC) = {mind:.3e}; max angle A = {maxA:.4f} < pi/2")
