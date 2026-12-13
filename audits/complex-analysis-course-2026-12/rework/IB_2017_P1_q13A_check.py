"""Blind audit check for IB/2017/P1/q13A (Claude Opus 5.5 fresh auditor).
Numerical tests of the contour-closure results with concrete f, g."""
from mpmath import mp, quad, mpc, mpf, pi, inf

mp.dps = 25
c = mpf(1)

def line_int(fun, lam, height):
    # (1/(2 pi i)) int_{-inf+i h}^{inf+i h} fun(z)/(z-lam) dz, dz = dx
    # break points around Re(lam) so near-singular integrands are resolved
    x0 = lam.real
    pts = sorted(set([-10, 0, 10] + [x0 + d for d in (-1, -0.1, -0.01, 0, 0.01, 0.1, 1)]))
    val = quad(lambda x: fun(mpc(x, height))/(mpc(x, height) - lam), [-inf] + pts + [inf])
    return val/(2j*pi)

# (a) f analytic on Im z >= -c (pole at -3i below the line), z f -> 0
am = mpc(0.3, -3)
f = lambda z: 1/(z - am)**2
for lam in [mpc(0, 0), mpc(1, -0.5), mpc(-2, 4), mpc(0.2, -0.99)]:
    F = line_int(f, lam, -c)
    print("(a) lam =", lam, " F =", F, " f(lam) =", f(lam), " |diff| =", abs(F - f(lam)))
    assert abs(F - f(lam)) < 1e-15

# (b) g with simple poles alpha+ (Im > c) and alpha- (Im < -c)
ap = mpc(0.5, 2)
amm = mpc(-0.7, -2.5)
g = lambda z: 1/((z - ap)*(z - amm))
rp = 1/(ap - amm)  # residue of g at alpha+
phi_ap = -1/(ap - amm)**2  # regular part of g at alpha+

H = lambda lam: line_int(g, lam, -c)
J = lambda lam: -line_int(g, lam, c)

# (i) H = g(lam) + r+/(alpha+ - lam) for Im lam > -c, lam != alpha+; H(alpha+) = phi(alpha+)
for lam in [mpc(0, 0), mpc(2, 0.5), mpc(-1, 3), mpc(0.5, 2.0001), mpc(0, -0.9)]:
    pred = g(lam) + rp/(ap - lam)
    val = H(lam)
    print("(i) lam =", lam, " H =", val, " predicted =", pred, " |diff| =", abs(val - pred))
    assert abs(val - pred) < 1e-10
val = H(ap)
print("(i) lam = alpha+: H =", val, " phi(alpha+) =", phi_ap, " |diff| =", abs(val - phi_ap))
assert abs(val - phi_ap) < 1e-15

# (ii) J = r+/(lam - alpha+) for Im lam < c
for lam in [mpc(0, 0), mpc(1, -4), mpc(-3, 0.9), mpc(0, -2.5) + mpf('0.01')]:
    pred = rp/(lam - ap)
    val = J(lam)
    print("(ii) lam =", lam, " J =", val, " predicted =", pred, " |diff| =", abs(val - pred))
    assert abs(val - pred) < 1e-12

# (iii) H + J = g in the strip
for lam in [mpc(0, 0), mpc(1.5, -0.7), mpc(-4, 0.95)]:
    s = H(lam) + J(lam)
    print("(iii) lam =", lam, " H+J =", s, " g =", g(lam), " |diff| =", abs(s - g(lam)))
    assert abs(s - g(lam)) < 1e-15
print("ALL CHECKS PASSED")
