import numpy as np, itertools, math
from scipy.optimize import minimize_scalar, brentq
from scipy.stats import binom, chi2
def pmf(x,p,l): return (p if x==0 else 0)+(1-p)*l**x*math.exp(-l)/math.factorial(x)
def L(X,p,l): return math.prod(pmf(x,p,l) for x in X)
# minimal sufficiency: ratio constant in parameters <=> same (n0,S)
pts=[(0,.5),(0,1.7),(.3,.5),(.6,2.2),(.9,1.1)]; S=list(itertools.product(range(4),repeat=3))
for X in S:
    for Y in S:
        r=[L(X,*q)/L(Y,*q) for q in pts]; const=max(r)/min(r)-1<1e-9
        assert const==((X.count(0),sum(X))==(Y.count(0),sum(Y)))
print("ratio constant iff (n0,S) equal: checked for all pairs, n=3, x<=3")
l0=1.3
for X in S:
    assert abs(L(X,.5,l0)/L(X,0,l0)-2**-3*(1+math.exp(l0))**X.count(0))<1e-9
print("LR = 2^-n (1+e^l0)^n0 ok")
# UMP: knapsack comparison: best power among tests based on n0-levels of size<=alpha equals power of {n0>=k}
n=6
for k in range(1,n+1):
    p0=binom.pmf(range(n+1),n,math.exp(-l0)); al=p0[k:].sum()
    for p1 in(.05,.3,.5,.9,1.0):
        q=binom.pmf(range(n+1),n,p1+(1-p1)*math.exp(-l0)); best=max(sum(q[list(c)]) for r in range(n+2) for c in itertools.combinations(range(n+1),r) if sum(p0[list(c)])<=al+1e-12)
        assert best<=q[k:].sum()+1e-12
print("{n0>=k} is most powerful against each pi1 tried (incl. 1)")
# W simulation under pi=1/2
rng=np.random.default_rng(1)
def W(X):
    n=len(X);n0=(X==0).sum();s=X.sum()
    l=lambda p,la:n0*np.log(p+(1-p)*np.exp(-la))+(n-n0)*(np.log1p(-p)-la)+s*np.log(la)
    xb=s/(n-n0); la=brentq(lambda u:u/(1-np.exp(-u))-xb,1e-9,50) if xb>1 else 1e-9
    p=1-(1-n0/n)/(1-np.exp(-la))
    if p<0:p,la=0,s/n
    return 2*(l(p,la)+minimize_scalar(lambda u:-l(.5,u),bounds=(1e-6,30),method='bounded',options={'xatol':1e-9}).fun)
w=np.array([W(rng.poisson(2,400)*(rng.random(400)<.5)) for _ in range(5000)])
print("W under H0: mean",w.mean().round(3),"(1), var",w.var().round(3),"(2); P(W>chi2_1 95%)",(w>chi2.ppf(.95,1)).mean(),"P(W>90%)",(w>chi2.ppf(.9,1)).mean())
assert w.min()>-1e-6 and abs(w.mean()-1)<.08 and abs((w>chi2.ppf(.95,1)).mean()-.05)<.012
