"""Blind audit check for IB/2004/P4/q4E (Claude Opus 5.5 fresh auditor)."""
import cmath, math
import numpy as np
from scipy.integrate import quad

z0 = 3 + 3j
# (i) D = {|z - z0| < 1} lies in Re z > 2 and in D' (no point on (-inf,0]).
ts = np.linspace(0, 2*np.pi, 2001)
minre = min((z0 + np.exp(1j*t)).real for t in ts)
print("min Re z on boundary of D:", round(minre, 12), "(> 0, so D in right half-plane)")
assert minre >= 2 - 1e-12

# Primitive L(z) = c + int_[z0,z] dw/w with c = ln|z0| + i pi/4; check e^L = z and f = e^{L/2} squares to z.
c = math.log(abs(z0)) + 1j*math.pi/4
assert abs(cmath.exp(c) - z0) < 1e-12
def L(z):
    re = quad(lambda s: ((z - z0)/(z0 + s*(z - z0))).real, 0, 1, epsabs=1e-13)[0]
    im = quad(lambda s: ((z - z0)/(z0 + s*(z - z0))).imag, 0, 1, epsabs=1e-13)[0]
    return c + re + 1j*im
rng = np.random.default_rng(0)
maxerr = 0
for _ in range(200):
    r, th = math.sqrt(rng.random())*0.999, rng.random()*2*math.pi
    z = z0 + r*cmath.exp(1j*th)
    Lz = L(z)
    f = cmath.exp(Lz/2)
    maxerr = max(maxerr, abs(cmath.exp(Lz) - z), abs(f*f - z), abs(f - cmath.sqrt(z)))
print("max |e^L - z|, |f^2 - z|, |f - principal sqrt| over 200 points of D:", f"{maxerr:.2e}")
assert maxerr < 1e-9
print("f(3+3i) =", cmath.exp(c/2), " (= 18^(1/4) e^{i pi/8})")

# (iii) principal branch G = exp(Log z / 2) on D' jumps across the negative real axis.
for eps in [1e-3, 1e-6, 1e-9]:
    up, dn = cmath.sqrt(complex(-1, eps)), cmath.sqrt(complex(-1, -eps))
    print(f"eps={eps:g}: G(-1+i eps)={up:.6f}, G(-1-i eps)={dn:.6f}")
assert abs(cmath.sqrt(complex(-1, 1e-12)) - 1j) < 1e-6 and abs(cmath.sqrt(complex(-1, -1e-12)) + 1j) < 1e-6

# Alternative argument: H(w) = F(w^2)/w would satisfy H^2 = 1; with F = principal sqrt, H = +-1 jumps.
print("H(w) = sqrt(w^2)/w at w = i e^{-0.01 i} and i e^{+0.01 i}:",
      cmath.sqrt((1j*cmath.exp(-0.01j))**2)/(1j*cmath.exp(-0.01j)),
      cmath.sqrt((1j*cmath.exp(0.01j))**2)/(1j*cmath.exp(0.01j)))
print("ALL CHECKS PASSED")
