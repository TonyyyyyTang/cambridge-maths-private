import cmath, math, random
import sympy as sp
x, y = sp.symbols('x y', real=True)
z = x + sp.I*y
w = (sp.I + z)/(sp.I - z)
target = (1 - x**2 - y**2 - 2*sp.I*x)/(x**2 + (1 - y)**2)
assert sp.simplify(sp.expand_complex(w - target)) == 0
print("w = (1-x^2-y^2-2ix)/|i-z|^2: ok")
phi = sp.atan(2*x/(x**2 + y**2 - 1))
assert sp.simplify(sp.diff(phi, x, 2) + sp.diff(phi, y, 2)) == 0
print("Laplacian of phi = 0 symbolically: ok")
random.seed(1)
n = [0, 0]
for _ in range(20000):
    a, b = random.uniform(-4, 4), random.uniform(-4, 4)
    s = a*a + b*b - 1
    if abs(s) < 1e-3: continue
    W = (1j + complex(a, b))/(1j - complex(a, b))
    p = math.atan(2*a/s)
    if s < 0:
        assert W.real > 0 and abs(p - cmath.log(W).imag) < 1e-9; n[0] += 1
    else:
        assert W.real < 0 and abs(p - cmath.log(-W).imag) < 1e-9; n[1] += 1
print("phi = Im Log w (|z|<1), Im Log(-w) (|z|>1): ok at", n, "points")
for t in (0.3, 2.0, 4.0):
    v = [math.atan(2*r*math.cos(t)/(r*r - 1)) for r in (1 - 1e-7, 1 + 1e-7)]
    print("jump across |z|=1 at angle", t, "=", round(v[1] - v[0], 5))
