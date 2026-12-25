import numpy as np
from scipy import stats, optimize
rng=np.random.default_rng(1)
x=np.array([.5,-1.,2.,3.,.2,1.5]);n=len(x);S=x@x;b,s=1.3,.8
# MLE against direct numerical maximisation
Y=b*x+s*rng.normal(size=n)
nll=lambda p:n/2*np.log(2*np.pi*np.exp(p[1]))+((Y-p[0]*x)**2).sum()/(2*np.exp(p[1]))
o=optimize.minimize(nll,[0,0],method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-13,maxiter=5000))
bh=x@Y/S;sh=((Y-bh*x)**2).mean(); print("numeric MLE",o.x[0],np.exp(o.x[1]),"formula",bh,sh)
assert abs(o.x[0]-bh)<1e-6 and abs(np.exp(o.x[1])-sh)<1e-6
M=200000;Y=b*x+s*rng.normal(size=(M,n));bh=Y@x/S;sh=((Y-np.outer(bh,x))**2).mean(1)
def ks(z,d): return stats.kstest(z,d).pvalue
p=[ks((bh-b)*np.sqrt(S)/s,'norm'),ks(n*sh/s**2,stats.chi2(n-1).cdf),ks((bh-b)*np.sqrt(S)/np.sqrt(n*sh/(n-1)),stats.t(n-1).cdf)]
print("KS p-values: normal, chi2_{n-1}, t_{n-1}",p); assert min(p)>1e-3
wrong=[ks(n*sh/s**2,stats.chi2(n).cdf),ks((bh-b)*np.sqrt(S/sh),stats.t(n-1).cdf)]
print("controls (chi2_n; t without n/(n-1))",wrong); assert max(wrong)<1e-6
g=np.digitize(bh,np.quantile(bh,[.25,.5,.75]));h=np.digitize(sh,np.quantile(sh,[.25,.5,.75]))
q=stats.chi2_contingency(np.histogram2d(g,h,4)[0])[1]; print("independence p",q); assert q>1e-3
for b0 in(1.3,1.0):
    T=(bh-b0)*np.sqrt(S)/np.sqrt(n*sh/(n-1)); rej=(abs(T)>stats.t(n-1).ppf(.975)).mean()
    nc=(b-b0)*np.sqrt(S)/s; pw=stats.nct(n-1,nc).sf(stats.t(n-1).ppf(.975))+stats.nct(n-1,nc).cdf(-stats.t(n-1).ppf(.975)) if nc else .05
    print("beta0",b0,"rejection rate",rej,"theory",pw); assert abs(rej-pw)<.004
# LR identity
T2=(bh-1)**2*S/(n*sh/(n-1)); L=((Y-x)**2).mean(1)/sh; assert np.allclose(L,1+T2/(n-1)); print("LR identity ok")
# the chi2 p-value above (seed 1) is lowish: repeat on 20 fresh seeds; p-values should look uniform
ps=[]
for seed in range(100,120):
    r=np.random.default_rng(seed);Y=b*x+s*r.normal(size=(M,n));bb=Y@x/S
    ps.append(ks(((Y-np.outer(bb,x))**2).sum(1)/s**2,stats.chi2(n-1).cdf))
print("chi2_{n-1} p-values, 20 fresh seeds",np.round(np.sort(ps),3)); assert ks(ps,'uniform')>.01
print("uniformity of these p-values",ks(ps,'uniform'))
