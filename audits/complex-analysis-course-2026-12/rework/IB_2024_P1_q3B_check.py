"""Blind audit check for IB/2024/P1/q3B (f(z)=cosh(pi z) on the half-strip)."""
import cmath, math, random
import sympy as sp

z = sp.symbols('z')
f = sp.cosh(sp.pi*z)
fp = sp.diff(f, z)
fpp = sp.diff(f, z, 2)
# critical points z = i n
for n in range(-3, 4):
    zn = sp.I*n
    assert sp.simplify(fp.subs(z, zn)) == 0
    assert sp.simplify(fpp.subs(z, zn) - sp.pi**2*(-1)**n) == 0
    assert sp.simplify(f.subs(z, zn) - (-1)**n) == 0
print("f'(in)=0, f''(in)=pi^2(-1)^n != 0, f(in)=(-1)^n for n=-3..3")
# sinh(pi z)=0 only at z=in: |sinh(pi(x+iy))|^2 = sinh^2(pi x)+sin^2(pi y)
x, y = sp.symbols('x y', real=True)
expr = sp.expand_complex(sp.sinh(sp.pi*(x+sp.I*y)))
mod2 = sp.simplify(sp.re(expr)**2 + sp.im(expr)**2 - (sp.sinh(sp.pi*x)**2 + sp.sin(sp.pi*y)**2))
assert mod2 == 0
print("|sinh(pi z)|^2 = sinh^2(pi x) + sin^2(pi y) verified")

random.seed(1)
F = lambda w: cmath.cosh(math.pi*w)
# forward: S -> upper half-plane
for _ in range(20000):
    w = complex(random.expovariate(0.5) + 1e-9, random.uniform(1e-6, 1-1e-6))
    assert F(w).imag > 0
print("20000 random points of S map into Im zeta > 0")
# inverse: every zeta in UHP has exactly one preimage in S
def preimage(zeta):
    # solve t^2 - 2 zeta t + 1 = 0, choose |t|>1, then z = log(t)/pi
    d = cmath.sqrt(zeta*zeta - 1)
    t1, t2 = zeta + d, zeta - d
    ts = [t for t in (t1, t2) if abs(t) > 1]
    assert len(ts) == 1
    return cmath.log(ts[0]) / math.pi
for _ in range(20000):
    zeta = complex(random.uniform(-50, 50), random.expovariate(0.2) + 1e-9)
    w = preimage(zeta)
    assert w.real > 0 and 0 < w.imag < 1, (zeta, w)
    assert abs(F(w) - zeta) < 1e-8*max(1, abs(zeta))
print("20000 random zeta in UHP have a preimage in S (unique root |t|>1)")
# boundary segments
for xv in [0.01, 0.5, 1, 3]:
    assert abs(F(complex(xv, 0)) - math.cosh(math.pi*xv)) < 1e-12
    assert abs(F(complex(xv, 1)) + math.cosh(math.pi*xv)) < 1e-9
for yv in [0.01, 0.3, 0.5, 0.99]:
    assert abs(F(complex(0, yv)) - math.cos(math.pi*yv)) < 1e-12
print("L1 -> (1,inf), L2 -> (-1,1) via cos(pi y), L3 -> (-inf,-1) verified")
