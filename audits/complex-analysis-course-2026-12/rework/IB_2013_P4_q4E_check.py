# Blind audit check for IB/2013/P4/q4E (Claude Opus 5.5 fresh auditor)
import numpy as np, sympy as sp
z = sp.symbols('z')
p = z**8 + 3*z**7 + 6*z**2 + 1
# Rouche bounds (exact)
print("|z|=2: |3z^7| =", 3*2**7, " bound on rest =", 2**8 + 6*2**2 + 1)
print("|z|=1: |6z^2| =", 6, " bound on rest =", 1 + 3 + 1)
# Numerical roots
roots = np.roots([1, 3, 0, 0, 0, 0, 6, 0, 1])
mods = sorted(abs(roots))
print("root moduli:", [round(m, 6) for m in mods])
print("inside |z|<1:", sum(m < 1 for m in mods), " in 1<|z|<2:", sum(1 < m < 2 for m in mods), " |z|>2:", sum(m > 2 for m in mods))
# Exact-ish: count real roots and isolate with sympy
print("sympy real roots count:", len(sp.real_roots(sp.Poly(p, z))))
# Argument-principle numeric count on circles
def count(R, M=200000):
    t = np.linspace(0, 2*np.pi, M, endpoint=False)
    zz = R*np.exp(1j*t)
    vals = zz**8 + 3*zz**7 + 6*zz**2 + 1
    ang = np.unwrap(np.angle(np.append(vals, vals[0])))
    return round((ang[-1]-ang[0])/(2*np.pi))
print("winding |z|=1:", count(1.0), " winding |z|=2:", count(2.0))
