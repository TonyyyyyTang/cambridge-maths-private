import sympy as sp, numpy as np
x=sp.symbols('x')
# Picard iterates of Tf=1+int_0^x f(t^2)dt, exact, against the closed series
f=sp.Integer(1); K=6; its=[f]
for k in range(K):
    f=1+sp.integrate(sp.expand(f.subs(x,x**2)),x); its.append(sp.expand(f))
def series(K):
    s=0;p=sp.Integer(1)
    for k in range(K+1):
        if k: p*=2**k-1
        s+=x**(2**k-1)/p
    return s
assert sp.expand(its[-1]-series(K))==0
S=series(K)
# ODE residual is only the last term omitted
res=sp.expand(sp.diff(S,x)-S.subs(x,x**2)); print("ODE residual:",res)
assert len(sp.Add.make_args(res))==1
assert S.subs(x,0)==1 and sp.diff(S,x).subs(x,0)==1
# contraction constant a on C[0,a]
for a in (0.3,0.9,0.99):
    t=np.linspace(0,a,2001); rng=np.random.default_rng(0)
    for _ in range(50):
        c=rng.normal(size=8); h=np.polynomial.Polynomial(c)
        g=np.polynomial.Polynomial(np.insert(c,range(1,8),0)).integ() # int_0^x h(t^2)
        assert abs(g(t)).max()<=a*abs(h(t)).max()*(1+1e-9)
# independent start converges to same limit on [0,.9]
g=sp.cos(3*x).series(x,0,8).removeO()
for k in range(7): g=1+sp.integrate(sp.expand(g.subs(x,x**2)),x)
G=sp.lambdify(x,g);H=sp.lambdify(x,S);t=np.linspace(0,.9,500)
e=abs(G(t)-H(t)).max();print("sup diff on [0,.9] from another start:",e);assert e<1e-3
print("OK")
