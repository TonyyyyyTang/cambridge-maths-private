"""Audit check for IB/2004/P3/q6D (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
import mpmath as mp
t, T, w, a, b = sp.symbols('t T omega a b', real=True)
s = sp.sin(w*T)
xc = (a*sp.sin(w*(T-t)) + b*sp.sin(w*t))/s
xd = sp.diff(xc, t)
# 1. ODE and boundary values (symbolic)
print("xc'' + w^2 xc =", sp.simplify(sp.diff(xc, t, 2) + w**2*xc))
print("xc(0) =", sp.simplify(xc.subs(t, 0)), "; xc(T) =", sp.simplify(xc.subs(t, T)))
# 2. boundary form of S[xc] equals the claimed closed form (symbolic)
S_bdry = sp.Rational(1, 2)*((xc*xd).subs(t, T) - (xc*xd).subs(t, 0))
S_claim = w/(2*s)*((a**2+b**2)*sp.cos(w*T) - 2*a*b)
print("S_bdry - S_claim =", sp.simplify(S_bdry - S_claim))
# 3. integrand identity: L - d/dt(x xdot/2) = -(x/2)(xddot + w^2 x) = 0 on xc
L = sp.Rational(1, 2)*(xd**2 - w**2*xc**2)
print("L - d/dt(xc xc'/2) =", sp.simplify(L - sp.diff(xc*xd/2, t)))
# 4. numeric: direct integral of S, and first variation for several eta
mp.mp.dps = 30
for (av, bv, wv, Tv) in [(0.3, -1.25, 1.3, 1.7), (2.0, 0.5, 0.7, 4.0), (-1.0, 1.0, 3.0, 2.5)]:
    sub = {a: av, b: bv, w: wv, T: Tv}
    f_x = sp.lambdify(t, xc.subs(sub), 'mpmath'); f_xd = sp.lambdify(t, xd.subs(sub), 'mpmath')
    S_num = mp.quad(lambda u: 0.5*(f_xd(u)**2 - wv**2*f_x(u)**2), [0, Tv])
    print(f"a={av},b={bv},w={wv},T={Tv}: S_quad={mp.nstr(S_num,15)}, S_claim={mp.nstr(sp.N(S_claim.subs(sub),30),15)}")
    for k in (1, 2, 3):
        eta = lambda u, k=k: mp.sin(k*mp.pi*u/Tv) + u*(Tv-u)
        etad = lambda u, k=k: k*mp.pi/Tv*mp.cos(k*mp.pi*u/Tv) + Tv - 2*u
        dS = mp.quad(lambda u: f_xd(u)*etad(u) - wv**2*f_x(u)*eta(u), [0, Tv])
        print(f"   first variation, eta_{k}: {mp.nstr(dS, 5)}")
