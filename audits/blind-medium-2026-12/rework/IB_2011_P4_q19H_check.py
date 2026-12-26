import numpy as np
from scipy.optimize import minimize
from scipy.stats import beta,kstest
rng=np.random.default_rng(1)
def nll(m,s2,d): return .5*len(d)*np.log(2*np.pi*s2)+((d-m)**2).sum()/(2*s2)
for n in (2,5,9):
    x=rng.normal(1,2,n); y=rng.normal(-1,1,n); S=lambda d:((d-d.mean())**2).sum(); T=S(x)/(S(x)+S(y))
    o=dict(method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-12,maxiter=20000,maxfev=20000))
    f1=minimize(lambda t:nll(t[0],np.exp(t[1]),x),[0,0],**o).fun+minimize(lambda t:nll(t[0],np.exp(t[1]),y),[0,0],**o).fun
    f0=minimize(lambda t:nll(t[0],np.exp(t[2]),x)+nll(t[1],np.exp(t[2]),y),[0,0,0],**o).fun
    print(n,"2logLR",2*(f0-f1),"claim",-n*np.log(4*T*(1-T))); assert abs(2*(f0-f1)+n*np.log(4*T*(1-T)))<1e-6
for n in (2,4,10):
    M=200000; X=rng.normal(3,1.7,(M,n)); Y=rng.normal(-5,1.7,(M,n))
    sx=(X**2).sum(1)-X.sum(1)**2/n; sy=(Y**2).sum(1)-Y.sum(1)**2/n; T=sx/(sx+sy); b=(n-1)/2
    lo,hi=beta.ppf([.025,.975],b,b); size=np.mean((T<lo)|(T>hi)); ks=kstest(T,beta(b,b).cdf)
    print(n,"size",size,"KS p",ks.pvalue); assert abs(size-.05)<.0025 and ks.pvalue>1e-3 and abs(lo+hi-1)<1e-9
print("PASS")
