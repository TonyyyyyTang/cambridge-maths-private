import numpy as np, sympy as sp
rng=np.random.default_rng(1)
# 1. Tail bound sum_{n>N} n^{-1-e} <= 1/(e N^e), and uniform tail of a random admissible series.
c,e=2.0,0.5
M=20000; n=np.arange(1,M+1)
a=c*rng.uniform(-1,1,M)/n**(1+e); b=c*rng.uniform(-1,1,M)/n**(1+e)
xs=np.linspace(-7,7,301)
full=np.array([np.sum(a*np.cos(n*x)+b*np.sin(n*x)) for x in xs])
for N in (10,100,1000):
    k=n[:N]
    part=np.array([np.sum(a[:N]*np.cos(k*x)+b[:N]*np.sin(k*x)) for x in xs])
    assert np.max(abs(full-part)) <= 2*c/(e*N**e)
shift=np.array([np.sum(a*np.cos(n*(x+2*np.pi))+b*np.sin(n*(x+2*np.pi))) for x in xs])
assert np.max(abs(full-shift))<1e-8
# 2. Exact closed form with b_n = 1/n^3 (c=1, epsilon=1), a_n = 1/n^4 (<= 1/n^3).
x=sp.symbols('x')
F=(sp.pi**2*x/6-sp.pi*x**2/4+x**3/12)+(sp.pi**4/90-sp.pi**2*x**2/12+sp.pi*x**3/12-x**4/48)
G=sp.diff(F,x); Fn=sp.lambdify(x,F); Gn=sp.lambdify(x,G)
for t in np.linspace(0,2*np.pi,41):
    f=np.sum(np.cos(n*t)/n**4+np.sin(n*t)/n**3)
    g=-np.sum(np.sin(n*t)/n**3)+np.sum(np.cos(n*t)/n**2)
    assert abs(f-Fn(t))<1e-8 and abs(g-Gn(t))<1e-4
# one-sided derivatives of the periodic function agree at the join x=0 ~ 2pi
assert sp.simplify(F.subs(x,0)-F.subs(x,2*sp.pi))==0
assert sp.simplify(G.subs(x,0)-G.subs(x,2*sp.pi))==0
# 3. Termwise derivative of the general term
A,B,k=sp.symbols('A B k',positive=True); t=sp.symbols('t')
term=A*sp.cos(k*t)+B*sp.sin(k*t); dterm=-k*A*sp.sin(k*t)+k*B*sp.cos(k*t)
assert sp.simplify(sp.diff(term,t)-dterm)==0
print("PASS tail bounds, periodicity, closed-form series and its termwise derivative")
