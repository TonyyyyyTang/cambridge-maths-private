"""Blind audit check for IB/2005/P2/q15E (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
from scipy.optimize import brentq, minimize_scalar
import math

z, k, z0, lam = sp.symbols('z k z0 lambda', positive=True)
r = sp.Function('r')
rp = sp.Symbol('rp')
R_ = sp.Symbol('R_', positive=True)

# 1. Beltrami identity: d/dz(F - r' F_r') = F_z + r'(F_r - d/dz F_r') for general F(z,r,r')
# concrete test with an arbitrary F(r,r') with no explicit z dependence
Fc = lambda R, P: R**3*P**2 + sp.sin(R)*P**4 + sp.exp(P)*R
Rz, Pz = r(z), r(z).diff(z)
Fval = Fc(Rz, Pz)
Rs, Ps = sp.symbols('Rs Ps')
FR = sp.diff(Fc(Rs, Ps), Rs).subs({Rs: Rz, Ps: Pz})
FP = sp.diff(Fc(Rs, Ps), Ps).subs({Rs: Rz, Ps: Pz})
beltrami = sp.diff(Fval - Pz*FP, z)
EL = sp.diff(FP, z) - FR
print("Beltrami identity d/dz(F - r'F_r') + r'*EL == 0:", sp.simplify(beltrami + Pz*EL) == 0)

# 2. soap film: F = r sqrt(1+r'^2); first integral r/sqrt(1+r'^2)
Fs = Rs*sp.sqrt(1+Ps**2)
first = sp.simplify(Fs - Ps*sp.diff(Fs, Ps))
print("soap-film first integral F - r'F_r' =", first)

# 3. r = cosh(k z)/k satisfies first integral (=1/k) and EL r r'' = 1 + r'^2
rc = sp.cosh(k*z)/k
fi = sp.simplify(first.subs({Rs: rc, Ps: sp.diff(rc, z)}))
print("first integral on cosh solution minus 1/k:", sp.simplify(fi.rewrite(sp.exp) - 1/k))
print("EL r r'' - (1+r'^2) on cosh solution:", sp.simplify(rc*sp.diff(rc, z, 2) - 1 - sp.diff(rc, z)**2))
# full EL from Fs
ELs = sp.diff(sp.diff(Fs, Ps).subs({Rs: Rz, Ps: Pz}), z) - sp.diff(Fs, Rs).subs({Rs: Rz, Ps: Pz})
ELs_c = sp.simplify(ELs.subs(r(z), rc).doit())
print("full EL residual on cosh solution:", sp.simplify(ELs_c.rewrite(sp.exp)))
# constant r=1/k satisfies first integral but not EL
rk = 1/k + 0*z
print("constant r=1/k: first integral minus 1/k =", sp.simplify(first.subs({Rs: rk, Ps: 0}) - 1/k),
      "; EL r r''-(1+r'^2) =", sp.simplify(rk*sp.diff(rk, z, 2) - 1 - sp.diff(rk, z)**2))

# 4. g(lam)=cosh(lam)/lam; g'(lam)=0 <=> lam*sinh - cosh = 0 <=> lam = coth lam
g = sp.cosh(lam)/lam
print("g'(lam) numerator:", sp.simplify(sp.diff(g, lam)*lam**2))
A = brentq(lambda a: a - 1/math.tanh(a), 0.5, 3)
print("A (root of A=coth A) =", A)
print("sinh A =", math.sinh(A), " cosh(A)/A =", math.cosh(A)/A)
res = minimize_scalar(lambda t: math.cosh(t)/t, bounds=(0.01, 10), method='bounded')
print("numerical min of cosh(t)/t: t* =", res.x, " value =", res.fun)
# monotonicity of lam*tanh(lam): derivative tanh + lam sech^2 > 0
d = sp.diff(lam*sp.tanh(lam), lam)
print("d/dlam(lam tanh lam) =", sp.simplify(d), "; sampled min over (0,20]:",
      min(float(d.subs(lam, 0.01*i)) for i in range(1, 2001)))
# count roots of cosh(t)/t = c for c above/below sinh A
import numpy as np
ts = np.linspace(1e-3, 20, 200001)
gv = np.cosh(ts)/ts
for c in [1.4, math.sinh(A)-1e-6, 1.6, 3.0]:
    s = np.sign(gv - c)
    print(f"R/H={c:.6f}: number of solutions kH =", int(np.sum(s[1:] != s[:-1])))
