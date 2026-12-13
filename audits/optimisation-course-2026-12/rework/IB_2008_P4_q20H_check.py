"""Blind audit check for IB/2008/P4/q20H (Claude Opus 5.5 fresh auditor)."""
import random
import sympy as sp
from scipy.optimize import minimize_scalar

K, L, lam, a, B, w, b = sp.symbols('K L lambda alpha beta w b', positive=True)
f = K**a * L**B

# Stationarity of the original Lagrangian K^a L^B + lam (b - K - wL)
Lag = f + lam*(b - K - w*L)
Ks = a*b/(a+B); Ls = B*b/((a+B)*w)
lam_s = sp.simplify(sp.diff(f, K).subs({K: Ks, L: Ls}))
print("lambda* =", sp.simplify(lam_s))
print("dL/dK at x* :", sp.simplify(sp.diff(Lag, K).subs({K: Ks, L: Ls, lam: lam_s})))
print("dL/dL at x* :", sp.simplify(sp.diff(Lag, L).subs({K: Ks, L: Ls, lam: lam_s})))
print("constraint residual:", sp.simplify(Ks + w*Ls - b))
phi = f.subs({K: Ks, L: Ls})
print("dphi/db - lambda* =", sp.simplify(sp.diff(phi, b) - lam_s))
print("lambda* - (a+B) phi/b =", sp.simplify(lam_s - (a+B)*phi/b))

# Log formulation: alpha log K + beta log L, multiplier mu = (a+B)/b
g = a*sp.log(K) + B*sp.log(L) + lam*(b - K - w*L)
sol = sp.solve([sp.diff(g, K), sp.diff(g, L), K + w*L - b], [K, L, lam], dict=True)
print("log-form solution:", sol)
mu = sol[0][lam]
print("d/db log phi - mu =", sp.simplify(sp.diff(sp.log(phi), b) - mu))

# Numerical cross-check: maximise along the budget line for random parameters
random.seed(1)
for _ in range(5):
    av, Bv, wv, bv = random.uniform(.05, .95), random.uniform(.05, .95), random.uniform(.2, 5), random.uniform(.2, 5)
    h = lambda k: -(k**av * ((bv - k)/wv)**Bv)
    r = minimize_scalar(h, bounds=(1e-12, bv - 1e-12), method='bounded', options={'xatol': 1e-12})
    kx = av*bv/(av+Bv)
    phin = lambda bb: (av*bb/(av+Bv))**av * (Bv*bb/((av+Bv)*wv))**Bv
    fd = (phin(bv+1e-6) - phin(bv-1e-6))/2e-6
    ln = float(lam_s.subs({a: av, B: Bv, w: wv, b: bv}))
    print(f"a={av:.3f} B={Bv:.3f} w={wv:.3f} b={bv:.3f}: K_num={r.x:.8f} K_formula={kx:.8f} "
          f"fd dphi/db={fd:.8f} lambda={ln:.8f}")
    assert abs(r.x - kx) < 1e-6 and abs(fd - ln) < 1e-6

# alpha+beta>1: Lagrangian unbounded along rays (sup = +inf), e.g. a=B=0.8
t = sp.symbols('t', positive=True)
expr = (t**sp.Rational(4,5))**2 - 2*t*(1 + 1)  # K=L=t, lam=2, w=1
print("a=B=4/5, K=L=t, lam=2, w=1: limit t->oo of f - lam(K+wL) =", sp.limit(expr, t, sp.oo))
print("ALL CHECKS PASSED")
