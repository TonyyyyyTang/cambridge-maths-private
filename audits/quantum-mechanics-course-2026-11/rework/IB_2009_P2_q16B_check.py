"""Checks for IB/2009/P2/q16B (blind audit rework)."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp

x, t = sp.symbols('x t', real=True); hb, m, k = sp.symbols('hbar m k', positive=True)
u, v = sp.Function('u', real=True)(x, t), sp.Function('v', real=True)(x, t); V = sp.Function('V', real=True)(x)
psi, con = u+sp.I*v, u-sp.I*v
j = lambda a, b: -sp.I*hb/(2*m)*(b*sp.diff(a, x)-a*sp.diff(b, x))   # a=psi, b=psi*
ut = -hb/(2*m)*sp.diff(v, x, 2)+V*v/hb                             # real/imag parts of the TDSE
vt = hb/(2*m)*sp.diff(u, x, 2)-V*u/hb
assert sp.expand(sp.I*hb*(ut+sp.I*vt)-(-hb**2/(2*m)*sp.diff(psi, x, 2)+V*psi)) == 0
assert sp.simplify(sp.diff(j(psi, con), x)+2*u*ut+2*v*vt) == 0

R1, R2, E = sp.symbols('R1 R2 E', real=True); R = R1+sp.I*R2
ph = (sp.exp(sp.I*k*x)+R*sp.exp(-sp.I*k*x))*sp.exp(-sp.I*E*t/hb)
phc = (sp.exp(-sp.I*k*x)+(R1-sp.I*R2)*sp.exp(sp.I*k*x))*sp.exp(sp.I*E*t/hb)
res = sp.simplify((sp.I*hb*sp.diff(ph, t)+hb**2/(2*m)*sp.diff(ph, x, 2))/ph)
assert sp.simplify(res-(E-hb**2*k**2/(2*m))) == 0
assert sp.simplify(sp.diff(sp.expand(ph*phc), t)) == 0
assert sp.simplify(sp.expand(j(ph, phc))-hb*k/m*(1-R1**2-R2**2)) == 0

# exact matching for general q, then q = 2k
q, a = sp.symbols('q a', positive=True); r, S, A, B = sp.symbols('r S A B')
sol = sp.solve([1+r-A-B, k*(1-r)-q*(A-B), A*sp.exp(sp.I*q*a)+B*sp.exp(-sp.I*q*a)-S,
                q*(A*sp.exp(sp.I*q*a)-B*sp.exp(-sp.I*q*a))-k*S], [r, S, A, B], dict=True)[0]
D = 2*sp.cos(q*a)-sp.I*(q/k+k/q)*sp.sin(q*a)
assert sp.simplify((sol[S]*D-2).rewrite(sp.exp)) == 0
fS, fr = sp.lambdify((k, q, a), sol[S]), sp.lambdify((k, q, a), sol[r])
for K in (0.3, 1.0, 2.2):
    for w in (0.2, 1.0, 3.7):
        T = 1/(1+9/16*np.sin(2*K*w)**2)
        assert abs(abs(fS(K, 2*K, w))**2-T) < 1e-12 and abs(abs(fr(K, 2*K, w))**2+T-1) < 1e-12

# independent route: integrate the ODE (hbar=1.3, m=0.8, V0=3E) back from x=a
h, M, En = 1.3, 0.8, 0.9; kk = np.sqrt(2*M*En)/h
def Tnum(w):
    f = lambda y, z: [z[1], -2*M*(En+3*En)/h**2*z[0]]
    z = solve_ivp(f, (w, 0), [1+0j, 1j*kk], rtol=1e-11, atol=1e-12).y[:, -1]
    return 1/abs((z[0]+z[1]/(1j*kk))/2)**2
for w in (0.3, 0.9, 1.6, 4.1):
    assert abs(Tnum(w)-1/(1+9/16*np.sin(w*np.sqrt(8*M*En)/h)**2)) < 1e-8
for n in (1, 2, 3):
    assert abs(Tnum(n*np.pi*h/np.sqrt(8*M*En))-1) < 1e-8
    assert abs(Tnum((n-.5)*np.pi*h/np.sqrt(8*M*En))-16/25) < 1e-8
print("PASS: continuity equation, E=hbar^2k^2/2m, d rho/dt=0, T formula (algebra and ODE), T=1 at a=n pi hbar/sqrt(8mE)")
