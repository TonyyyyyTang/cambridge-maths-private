"""Blind audit check for IB/2005/P1/q13F (C minus [-1,1] -> unit disc)."""
import cmath, math, random
import numpy as np
import sympy as sp

def s_of(z):
    return cmath.sqrt((z-1)/(z+1))      # principal branch, cut (-inf,0]
def g(z):
    s = s_of(z)
    return (s-1)/(s+1)

# symbolic identity: with z=(1+s^2)/(1-s^2), (s-1)/(s+1) = -z+(z+1)s and z = -(g+1/g)/2
S = sp.symbols('s')
Z = (1+S**2)/(1-S**2)
G = (S-1)/(S+1)
assert sp.simplify(G - (-Z + (Z+1)*S)) == 0
assert sp.simplify(Z + (G + 1/G)/2) == 0
print("symbolic: g = -z+(z+1)s and z = -(g+1/g)/2 verified")

random.seed(2)
pts = []
while len(pts) < 20000:
    z = complex(random.uniform(-5, 5), random.uniform(-5, 5))
    if abs(z.imag) < 1e-9 and -1 <= z.real <= 1:
        continue
    pts.append(z)
for z in pts:
    w = g(z)
    assert abs(w) < 1 and abs(w) > 0
    assert abs(-(w + 1/w)/2 - z) < 1e-8*max(1, abs(z))   # left inverse => injective
print("20000 points of Omega0: 0<|g|<1 and z = -(g+1/g)/2 recovered (g injective)")
# surjectivity onto D\{0}
for _ in range(20000):
    r = math.sqrt(random.random()); th = random.uniform(-math.pi, math.pi)
    w = r*cmath.exp(1j*th)
    if abs(w) < 1e-6:
        continue
    z = -(w + 1/w)/2
    assert not (abs(z.imag) < 1e-12 and -1 <= z.real <= 1)
    assert abs(g(z) - w) < 1e-7, (w, z, g(z))
print("20000 points w of D\\{0}: z=-(w+1/w)/2 lies in Omega0 and g(z)=w (onto D\\{0})")
# boundary behaviour
for xv in [-0.9, 0, 0.5, 0.99]:
    for eps in [1e-8, -1e-8]:
        assert abs(abs(g(complex(xv, eps))) - 1) < 1e-3
print("|g| -> 1 at both edges of the slit")
for R in [1e3, 1e6]:
    assert abs(g(R*cmath.exp(0.7j))) < 2/R
print("g(z) -> 0 as z -> infinity (g ~ -1/(2z))")
# topological obstruction: loop |z|=2 integral of 1/z is 2 pi i
t = np.linspace(0, 2*np.pi, 200001)
zz = 2*np.exp(1j*t)
I = getattr(np, "trapezoid", getattr(np, "trapz", None))(1/zz*1j*zz, t)
print("oint_{|z|=2} dz/z =", I, "(2 pi i: Omega0 not simply connected)")
assert abs(I - 2j*np.pi) < 1e-8
