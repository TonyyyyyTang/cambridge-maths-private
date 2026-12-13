"""Blind audit check for IB/2025/P4/q13C (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
import numpy as np
from scipy.integrate import quad

t = sp.Symbol('t', real=True)
m, g, a, T, A = sp.symbols('m g a T A', positive=True)
phi = sp.Function('phi')(t)
pd = phi.diff(t)
L = m*a**2*(1 - sp.cos(phi))*pd**2 - m*g*a*(1 + sp.cos(phi))
EL = sp.expand(sp.diff(L.diff(pd), t) - L.diff(phi))
print("EL(phi):", sp.factor(EL), "= 0")
target = 2*a*(1 - sp.cos(phi))*phi.diff(t, 2) + a*sp.sin(phi)*pd**2 - g*sp.sin(phi)
print("EL - m*a*(2a(1-cos)phi'' + a sin phi phi'^2 - g sin phi) =", sp.simplify(EL - m*a*target))

# u = cos(phi/2): check  -8a sin(phi/2) (u'' + g/(4a) u) == EL/m
u = sp.cos(phi/2)
w2 = g/(4*a)
expr = -8*a*sp.sin(phi/2)*(sp.diff(u, t, 2) + w2*u)
print("EL/(m a) - [-8a sin(phi/2)(u''+ (g/4a) u)] =", sp.simplify(sp.expand_trig(EL/(m*a) - expr)))

# spurious equilibrium at cusp phi = 0
print("EL at phi==0:", EL.subs(phi, 0).doit(), "; u''+w^2 u at phi==0:", (w2*1))

# Lagrangian in u
U, UD = sp.symbols('U UD')
f = 8*m*a**2*UD**2 - 2*m*g*a*U**2
Lu = f.subs({U: u, UD: sp.diff(u, t)})
print("f(u,u') - L(phi,phi') =", sp.simplify(sp.expand_trig(Lu - L)))
uu = sp.Function('u')(t)
fu = f.subs({U: uu, UD: uu.diff(t)})
ELu = sp.diff(fu.diff(uu.diff(t)), t) - fu.diff(uu)
print("EL(u):", sp.factor(ELu), " ; ELu/(16 m a^2) =", sp.simplify(ELu/(16*m*a**2)))
print("second derivatives: f_UDUD =", sp.diff(f, UD, 2), " f_UUD =", sp.diff(f, U, UD), " f_UU =", sp.diff(f, U, 2))

# exact expansion: S[u+eps*eta] - S[u] for u = A cos wt, eta = e_n
w = sp.sqrt(w2)
eps = sp.Symbol('eps')
n = sp.Symbol('n', positive=True, integer=True)
en = sp.sqrt(2/T)*sp.sin(n*sp.pi*t/T)
ub = A*sp.cos(w*t)
def S(uf):
    return sp.integrate(sp.expand(f.subs({U: uf, UD: sp.diff(uf, t)})), (t, 0, T), conds='none')
# generic case (T not a multiple of pi/omega*n resonance): substitute concrete n
for nv in (1, 2, 3):
    d = sp.simplify(S(ub + eps*en.subs(n, nv)) - S(ub))
    pr = eps**2*(8*m*a**2*(nv*sp.pi/T)**2 - 2*m*g*a)
    # numerical check at random generic parameter values (avoids Piecewise branches)
    vals = {m: 1.3, g: 9.81, a: 0.7, A: 0.4, T: 2.345, eps: 0.37}
    print(f"n={nv}: S[u+eps e_n]-S[u] - eps^2(8ma^2(n pi/T)^2-2mga) =", sp.N((d - pr).subs(vals)))
# orthonormality and derivative integrals
k = sp.Symbol('k', positive=True, integer=True)
ek = sp.sqrt(2/T)*sp.sin(k*sp.pi*t/T)
print("int e_n^2 =", sp.simplify(sp.integrate(en**2, (t, 0, T))),
      "; int e_1 e_2 =", sp.integrate((en*ek).subs({n: 1, k: 2}), (t, 0, T)),
      "; int e_n'^2 =", sp.simplify(sp.integrate(sp.diff(en, t)**2, (t, 0, T))))
t0 = sp.pi/w
print("t0 = pi/omega =", sp.simplify(t0))

# numerical sanity: random multi-mode eta, quadratic form vs sum formula
rng = np.random.default_rng(1)
mv, gv, av = 1.3, 9.81, 0.7
wv = np.sqrt(gv/(4*av)); t0v = np.pi/wv
for Tv in (0.9*t0v, 1.1*t0v):
    c = rng.normal(size=6)
    eta = lambda s: sum(c[j]*np.sqrt(2/Tv)*np.sin((j+1)*np.pi*s/Tv) for j in range(6))
    etad = lambda s: sum(c[j]*np.sqrt(2/Tv)*(j+1)*np.pi/Tv*np.cos((j+1)*np.pi*s/Tv) for j in range(6))
    Q = quad(lambda s: 8*mv*av**2*etad(s)**2 - 2*mv*gv*av*eta(s)**2, 0, Tv, limit=200)[0]
    Qs = sum(c[j]**2*(8*mv*av**2*((j+1)*np.pi/Tv)**2 - 2*mv*gv*av) for j in range(6))
    Q1 = 8*mv*av**2*(np.pi/Tv)**2 - 2*mv*gv*av
    print(f"T/t0={Tv/t0v:.2f}: quad={Q:.10f} sum={Qs:.10f}  e_1 coefficient={Q1:.6f}")
