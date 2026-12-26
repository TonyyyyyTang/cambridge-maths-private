import numpy as np, itertools
from sympy import symbols, integrate, Rational, prod, simplify
from scipy import stats
# exact: small T,n: brute-force posterior mean by integrating likelihood built patient by patient
T=2;q=symbols('q1:3',positive=True)
for n in(1,2,3):
  for X in itertools.product(range(1,T+2),repeat=n):
    L=1
    for t in X:
        for s in range(1,min(t,T+1)): L*=1-q[s-1]
        if t<=T: L*=q[t-1]
    pr=prod([T*u**(T-1) for u in q])
    J=lambda g:integrate(integrate((g*L*pr).expand(),(q[0],0,1)),(q[1],0,1))
    m=[sum(v>t for v in X) for t in range(T+1)]
    for M in(1,2):
        gam=1-prod([1-q[t] for t in range(M)])
        cl=1-prod([Rational(1+m[t],T+1+m[t-1]) for t in range(1,M+1)])
        assert simplify(J(gam)/J(1)-cl)==0
print("exact posterior mean PASS")
rng=np.random.default_rng(5); T,M=4,3; X=np.array([1,2,2,3,5,5,4]); m=[(X>t).sum() for t in range(T+1)]
g=1-np.prod([1-rng.beta(T+(X==t).sum(),1+m[t],400000) for t in range(1,M+1)],axis=0)
d=np.linspace(.4,1,1201); R=[np.where(D>=g,2*(D-g),g-D).mean() for D in d]
best=d[int(np.argmin(R))]; print("argmin",best,"F(argmin)",(g<=best).mean(),"1/3-quantile",np.quantile(g,1/3))
assert abs(best-np.quantile(g,1/3))<2e-3
print("PASS")
