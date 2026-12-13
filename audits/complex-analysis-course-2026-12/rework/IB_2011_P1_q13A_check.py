"""Blind audit check for IB/2011/P1/q13A (Claude Opus 5.5 fresh auditor)."""
import cmath, math, random
import sympy as sp
from scipy.integrate import quad

def Log(w):
    """log with arg in [-pi, pi) as in the question."""
    a = cmath.phase(w)
    if a == math.pi:
        a = -math.pi
    return complex(math.log(abs(w)), a)

def h(z, a):
    return (Log(z - a) - Log(z)) / z

random.seed(1)
# 1. h equals (1/z) Log(1 - a/z) for |z| > |a|, including on the negative real axis
maxerr = 0.0
for _ in range(20000):
    a = -random.uniform(0.01, 0.99)
    r = random.uniform(abs(a) * 1.0001, 10)
    t = random.uniform(-math.pi, math.pi)
    z = r * cmath.exp(1j * t)
    maxerr = max(maxerr, abs(h(z, a) - cmath.log(1 - a / z) / z))
for a in (-0.3, -0.9):
    for xr in (-1.0, -2.5, -7.0):          # points exactly on the cut
        for z in (complex(xr, 0.0), complex(xr, 1e-12), complex(xr, -1e-12)):
            maxerr = max(maxerr, abs(h(z, a) - cmath.log(1 - a / z) / z))
print("max |h - Log(1-a/z)/z| on |z|>|a| (incl. cut):", maxerr)

# 2. Laurent coefficients via sympy
w, a_s, Z = sp.symbols('w a z')
ser = sp.series(sp.log(1 - w), w, 0, 5).removeO()
lau = sp.expand(ser.subs(w, a_s / Z) / Z)
print("Laurent terms:", sp.collect(lau, Z))
print("coefficient of 1/z:", lau.coeff(Z, -1))

# 3. numerical contour integral over |z|=2 for several alpha, plus truncation check
for a in (-0.1, -0.5, -0.95):
    def integrand(t, part):
        z = 2 * cmath.exp(1j * t)
        val = h(z, a) * 2j * cmath.exp(1j * t)
        return val.real if part == 0 else val.imag
    re = quad(integrand, -math.pi, math.pi, args=(0,), limit=400, points=[0.0])[0]
    im = quad(integrand, -math.pi, math.pi, args=(1,), limit=400, points=[0.0])[0]
    z0 = 3 * cmath.exp(0.7j)
    approx = -a / z0**2 - a**2 / (2 * z0**3) - a**3 / (3 * z0**4)
    print(f"alpha={a}: integral = {re:+.2e} {im:+.2e}i ; |h - 3 terms| at |z|=3: {abs(h(z0,a)-approx):.2e} (leading omitted term a^4/(4*3^5)={a**4/972:.2e})")

# 4. h jumps across (alpha, 0) but not across (-inf, alpha)
a = -0.5
for xr in (-0.25, -2.0):
    jump = h(complex(xr, 1e-13), a) - h(complex(xr, -1e-13), a)
    print(f"jump of h across real axis at x={xr}: {jump:.3e}")
