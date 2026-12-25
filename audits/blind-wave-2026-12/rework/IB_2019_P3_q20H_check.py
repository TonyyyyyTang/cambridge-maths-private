import numpy as np
from scipy import stats
rng=np.random.default_rng(1)
mu,sig,n,m,al,N=1.7,2.3,6,9,0.07,200000
X=rng.normal(mu,sig,(N,n)); xb=X.mean(1); S=((X-xb[:,None])**2).sum(1)
ks=lambda d,c: stats.kstest(d,c).pvalue
print("KS p: Xbar",ks(xb,stats.norm(mu,sig/n**.5).cdf),"S/s2 chi2_{n-1}",ks(S/sig**2,stats.chi2(n-1).cdf))
# independence: joint cdf at grid of quantiles vs product
q=[.1,.3,.5,.7,.9]
d=max(abs(np.mean((xb<np.quantile(xb,a))&(S<np.quantile(S,b)))-a*b) for a in q for b in q)
print("max |joint-product| cdf",d); assert d<5e-3
P=np.sqrt(n)*(xb-mu)/np.sqrt(S*(n-1))           # as printed
print("KS p: (n-1)*printed ~ t_{n-1}",ks((n-1)*P,stats.t(n-1).cdf)," printed itself ~ t_{n-1}",ks(P,stats.t(n-1).cdf))
assert ks((n-1)*P,stats.t(n-1).cdf)>1e-3 and ks(P,stats.t(n-1).cdf)<1e-10
z=stats.norm.isf(al/2); t=stats.t(n-1).isf(al/2); hi,lo=stats.chi2(n-1).isf([al/2,1-al/2])
c=[np.mean(abs(xb-mu)<z*sig/n**.5),np.mean(abs(xb-mu)<t*np.sqrt(S/(n*(n-1)))),np.mean((S/hi<sig**2)&(sig**2<S/lo))]
print("coverage",c,"target",1-al); assert max(abs(np.array(c)-1+al))<4e-3
Y=rng.normal(-4,sig,(N,m)); T=((Y-Y.mean(1)[:,None])**2).sum(1)
F=(S/(n-1))/(T/(m-1)); r1=np.mean(F>stats.f(n-1,m-1).isf(al))
F2=((X-mu)**2).mean(1)/((Y+4)**2).mean(1); r2=np.mean(F2>stats.f(n,m).isf(al))
print("size, unequal n,ntilde:",r1,r2); assert max(abs(r1-al),abs(r2-al))<4e-3
r=1.8; pw=np.mean(r*F>stats.f(n-1,m-1).isf(al)); print("power var ratio 1.8:",pw,"formula",stats.f(n-1,m-1).sf(stats.f(n-1,m-1).isf(al)/r))
print("OK")
