import numpy as np
from scipy import stats, optimize, integrate
rng=np.random.default_rng(1)
# MLE by numerical maximisation
x=rng.normal(1.3,2.1,9)
f=lambda p: 0.5*len(x)*p[1]+0.5*np.sum((x-p[0])**2)*np.exp(-p[1])
r=optimize.minimize(f,[0,0],tol=1e-12)
assert abs(r.x[0]-x.mean())<1e-4 and abs(np.exp(r.x[1])-np.mean((x-x.mean())**2))<1e-3
# coverage by quadrature over W=n s^2/sigma^2 ~ chi2_{n-1}: given W, X0-mean ~ N(0,1+1/n)
for n in (2,3,5,12):
  for al in (.05,.2):
    g=np.sqrt(n/(n-1))*stats.t.ppf(1-al/2,n-1)
    # s=sqrt(W) ~ chi_{n-1}; half-width g*s/sqrt(n)*sqrt(1+1/n), sd sqrt(1+1/n)
    cov=integrate.quad(lambda s:(2*stats.norm.cdf(g*s/np.sqrt(n))-1)*stats.chi.pdf(s,n-1),0,np.inf)[0]
    assert abs(cov-(1-al))<1e-7,(n,al,cov)
# raw simulation of everything
N=400000;n=5;mu,s=2.,3.
X=rng.normal(mu,s,(N,n));X0=rng.normal(mu,s,N);m=X.mean(1);v=((X-m[:,None])**2).mean(1)
g=np.sqrt(n/(n-1))*stats.t.ppf(.95,n-1)
c=np.mean(abs(X0-m)<g*np.sqrt(v)*np.sqrt(1+1/n));print("simulated coverage (target .9)",c);assert abs(c-.9)<.003
assert stats.kstest(n*v/s**2,stats.chi2(n-1).cdf).statistic<.004
assert stats.kstest(m,stats.norm(mu,s/np.sqrt(n)).cdf).statistic<.004
a=m<mu;b=v<np.median(v);assert abs(np.mean(a&b)-.25)<.003
assert abs(np.corrcoef((m-mu)**2,v)[0,1])<.01
print("ALL PASS")
