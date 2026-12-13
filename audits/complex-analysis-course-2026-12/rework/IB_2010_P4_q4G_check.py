"""Blind audit checks for IB/2010/P4/q4G (Claude Opus 5.5 fresh auditor)."""
import numpy as np
import sympy as sp

z, a = sp.symbols('z a')
m, k = 3, 2
g = sp.exp(z) + 2          # analytic, nonzero at a = 0
h = sp.cos(z) + 1          # analytic, nonzero at 0
# Residue of f'/f at a zero of order m is m; at a pole of order k it is -k.
fz = z**m * g
fp = z**(-k) * h
assert sp.simplify(sp.residue(sp.diff(fz, z)/fz, z, 0)) == m
assert sp.simplify(sp.residue(sp.diff(fp, z)/fp, z, 0)) == -k
print("Res(f'/f) at zero of order 3 = 3; at pole of order 2 = -2")

# Numerical contour integral (1/2 pi i) \oint_{|z|=1} f'/f dz for test meromorphic functions.
def winding_integral(f, df, R=1.0, n=200000):
    t = np.linspace(0, 2*np.pi, n, endpoint=False)
    zz = R*np.exp(1j*t)
    dz = 1j*zz*(2*np.pi/n)
    return np.sum(df(zz)/f(zz)*dz)/(2j*np.pi)

Z = sp.symbols('Z')
cases = [
    # (expression, expected N - P inside |z| = 1)
    ((Z-0.3)**2*(Z+0.5j)/(Z-0.1-0.6j), 3 - 1),
    ((Z-0.3)**2*(Z+0.5j)/((Z-0.2+0.4j)**3*(Z-2)), 3 - 3),
    (sp.sin(Z)/(Z**4*(Z-3)), 1 - 4),
    (sp.exp(Z)*(Z-0.5)**5/(Z+0.25)**2, 5 - 2),
]
for expr, expected in cases:
    f = sp.lambdify(Z, expr, 'numpy')
    df = sp.lambdify(Z, sp.diff(expr, Z), 'numpy')
    val = winding_integral(f, df)
    # winding number of the image curve f(gamma) about 0, via continuous argument
    t = np.linspace(0, 2*np.pi, 200001)
    arg = np.unwrap(np.angle(f(np.exp(1j*t))))
    wind = (arg[-1] - arg[0])/(2*np.pi)
    print(f"{str(expr):45s} integral = {val.real:+.6f}{val.imag:+.1e}i  winding = {wind:+.6f}  expected {expected}")
    assert abs(val - expected) < 1e-6 and abs(wind - expected) < 1e-6
print("all checks passed")
