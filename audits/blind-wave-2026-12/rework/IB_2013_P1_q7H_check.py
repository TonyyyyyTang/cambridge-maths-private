import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(0);lam,mu=1.7,0.6
# MLE formulas against numerical maximisation (mu = min - e^a, lambda = e^b)
for n in (3,8):
    x=mu+rng.exponential(1/lam,n);mn=x.min()
    nll=lambda p:-(n*p[1]-np.exp(p[1])*(x-mn+np.exp(p[0])).sum())
    r=minimize(nll,[-2,0],method='Nelder-Mead',options=dict(maxiter=20000,maxfev=20000,xatol=1e-10,fatol=1e-13))
    L=1/(x.mean()-mn); best=n*np.log(L)-n
    print(n,"lambda num/formula",np.exp(r.x[1]),L,"mu num/formula",mn-np.exp(r.x[0]),mn)
    assert abs(np.exp(r.x[1])/L-1)<1e-4 and -r.fun<=best+1e-9
for n in (4,6,10):
    N=1000000 
    x=mu+rng.exponential(1/lam,(N,n));mn=x.min(1);xb=x.mean(1);L=1/(xb-mn)
    for nm,s,th in(("lam",L,n*lam/(n-2)),("mu",mn,mu+1/(n*lam)),("beta",xb,mu+1/lam)):
        z=(s.mean()-th)/(s.std()/N**.5)
        print(n,nm,"sim %.5f theory %.5f z %.2f"%(s.mean(),th,z)); assert abs(s.mean()/th-1)<.005
print("PASS")
