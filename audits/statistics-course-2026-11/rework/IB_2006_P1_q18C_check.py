import numpy as np, sympy as sp
# symbolic: density of M=min X_i from the survival function, then moments of M-1/(n lam)
t,th=sp.symbols('t theta',nonnegative=True); lam,u=sp.symbols('lambda u',positive=True)
n=sp.symbols('n',positive=True,integer=True)
x=sp.symbols('x',positive=True)
surv1=sp.integrate(lam*sp.exp(-lam*x),(x,u,sp.oo))      # P(X_i-theta>u)
assert sp.simplify(surv1-sp.exp(-lam*u))==0
g=sp.simplify(-sp.diff(sp.exp(-n*lam*u),u))              # density of M-theta
mean=sp.simplify(sp.integrate((th+u-1/(n*lam))*g,(u,0,sp.oo)))
var=sp.simplify(sp.integrate((u-1/(n*lam))**2*g,(u,0,sp.oo)))
assert sp.simplify(mean-th)==0 and sp.simplify(var-1/(n*lam)**2)==0
# conditional density of the sample given M is theta-free (n=3, minimum is x1=t)
a,b=sp.symbols('a b',positive=True)
joint=lam**3*sp.exp(-lam*((t-th)+(t+a-th)+(t+b-th)))
cond=sp.simplify(joint/(3*lam*sp.exp(-3*lam*(t-th))))
assert sp.simplify(sp.diff(cond,th))==0
assert sp.simplify(cond-sp.Rational(1,3)*lam**2*sp.exp(-lam*(a+b)))==0
# simulation, including theta=0 and n=1
rng=np.random.default_rng(1)
for N,L,T in [(1,2.,0.),(4,.7,1.3),(9,3.,5.)]:
    R=400000; est=(T+rng.exponential(1/L,(R,N))).min(1)-1/(N*L); s=1/(N*L)
    assert abs(est.mean()-T)<5*s/np.sqrt(R)
    assert abs(est.var()/s**2-1)<5*np.sqrt(8/R)
print("PASS min X_i - 1/(n lambda): unbiased, variance (n lambda)^-2, conditional law theta-free")
