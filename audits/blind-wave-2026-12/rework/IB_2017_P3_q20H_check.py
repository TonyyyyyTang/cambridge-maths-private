import numpy as np
from scipy import stats, optimize
rng=np.random.default_rng(0)
# (a) MLE by direct numerical maximisation; Gauss-Markov on random linear unbiased estimators
for _ in range(200):
    n=rng.integers(3,9); p=rng.integers(1,n); X=rng.normal(size=(n,p)); C=np.linalg.solve(X.T@X,X.T)
    # generic A with AX=I: weighted LS with random positive definite weight
    B=rng.normal(size=(n,n)); W=B@B.T+.1*np.eye(n); A=np.linalg.solve(X.T@W@X,X.T@W)
    assert np.allclose(A@X,np.eye(p)) and np.allclose(C@X,np.eye(p))
    ev=np.linalg.eigvalsh(A@A.T-C@C.T); assert ev.min()>-1e-8*max(1,ev.max())
# (b) numerical MLE
n=6; x=np.array([1.,-2,.5,3,0,1.5]); b=.7; s=1.3
for _ in range(5):
    Y=x*b+s*rng.normal(size=n)
    nll=lambda q: n/2*q[1]+((Y-x*q[0])**2).sum()/2/np.exp(q[1])
    r=optimize.minimize(nll,[0,0],method="Nelder-Mead",options=dict(xatol=1e-10,fatol=1e-12,maxiter=5000))
    bh=x@Y/(x@x); assert np.allclose([r.x[0],np.exp(r.x[1])],[bh,((Y-x*bh)**2).mean()],atol=1e-5)
# joint law
M=200000; Y=x*b+s*rng.normal(size=(M,n)); bh=Y@x/(x@x); sh=((Y-np.outer(bh,x))**2).mean(1)
p1=stats.kstest(bh,stats.norm(b,s/np.sqrt(x@x)).cdf).pvalue
p2=stats.kstest(n*sh/s**2,stats.chi2(n-1).cdf).pvalue
c=[np.corrcoef(f,g)[0,1] for f in (bh,(bh-b)**2) for g in (sh,sh**2)]
u=stats.norm(b,s/np.sqrt(x@x)).cdf(bh); v=stats.chi2(n-1).cdf(n*sh/s**2)
H,_,_=np.histogram2d(u,v,bins=8); p3=stats.chisquare(H.ravel()).pvalue
print("KS p-values",p1,p2,"joint product-law p",p3,"corrs",np.round(c,4))
assert min(p1,p2,p3)>1e-3 and max(map(abs,c))<.012
print("PASS")
