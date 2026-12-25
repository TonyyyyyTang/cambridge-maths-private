import numpy as np, sympy as sp
from scipy.optimize import minimize_scalar
from scipy.stats import norm
rng=np.random.default_rng(0)
mle=lambda x:(-x.mean()+np.sqrt(x.mean()**2+4*np.mean(x**2)))/2
for n in (1,2,5,50):
    for _ in range(20):
        mu=rng.uniform(.2,5); x=rng.normal(mu,mu,n)
        nll=lambda l:-norm.logpdf(x,np.exp(l),np.exp(l)).sum()
        G=np.linspace(-12,8,4001); l0=G[np.argmin([nll(l) for l in G])] if n<5 else np.log(mle(x))+.1
        r=minimize_scalar(nll,bounds=(l0-1,l0+1),method='bounded',options={'xatol':1e-10})
        assert abs(np.exp(r.x)/mle(x)-1)<1e-5
        g=mle(x)*np.exp(np.linspace(-6,6,2001)); assert min(-norm.logpdf(x[:,None],g,g).sum(0))>=nll(np.log(mle(x)))-1e-9
print("closed form = global numerical maximiser (80 samples, n=1,2,5,50)")
# sufficiency: two different samples with equal (sum, sum of squares) have equal likelihood for all mu
x=np.array([0.,3.,3.]); y=np.array([1.,1.,4.]); assert x.sum()==y.sum() and (x**2).sum()==(y**2).sum()
m=np.linspace(.1,10,500); L=lambda x:norm.logpdf(x[:,None],m,m).sum(0)
assert np.allclose(L(x),L(y)); print("likelihood depends on (sum x, sum x^2) only: OK")
# neither coordinate suffices alone
z=np.array([2.,2.,2.]); w=-x; print("sum alone fails:",np.ptp(L(x)-L(z))>1,"; sum of squares alone fails:",np.ptp(L(x)-L(w))>1)
x=rng.normal(2,2,10**6); print("consistency, mu=2, n=10^6:",mle(x)); assert abs(mle(x)-2)<.01
