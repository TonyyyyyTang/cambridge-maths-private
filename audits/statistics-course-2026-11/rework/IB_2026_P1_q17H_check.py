import numpy as np
from scipy import stats
rng=np.random.default_rng(3)
n,p0,p1=12,3,5; sig=1.7
X0=rng.normal(size=(n,p0)); X1=rng.normal(size=(n,p1))
X1[:,3]=X0@np.array([1.,-2,.5])            # column inside col(X0): degenerate, X rank deficient
X1[:,4]=X1[:,0]                            # repeated column
X1*=np.sqrt(n)/np.linalg.norm(X1,axis=0); b0=np.array([2.,-1,4])
P0=X0@np.linalg.solve(X0.T@X0,X0.T); M=np.eye(n)-P0
assert np.allclose(P0@P0,P0) and np.allclose(P0,P0.T) and np.allclose(M@X0,0)
# (i) MLE: score equations and local maximality
Y=X0@b0+sig*rng.normal(size=n); bh=np.linalg.lstsq(X0,Y,rcond=None)[0]
assert np.allclose(bh,np.linalg.solve(X0.T@X0,X0.T@Y))
s2=((Y-X0@bh)**2).sum()/n
ll=lambda b,v:-n/2*np.log(2*np.pi*v)-((Y-X0@b)**2).sum()/(2*v)
for _ in range(3000):
    e=10**rng.uniform(-4,0); assert ll(bh+e*rng.normal(size=p0),s2*np.exp(e*rng.normal()))<=ll(bh,s2)+1e-12
# (iii) pathwise identity
eps=sig*rng.normal(size=n); Y=X0@b0+eps; R=Y-X0@np.linalg.lstsq(X0,Y,rcond=None)[0]
assert np.allclose(R/sig,M@(eps/sig))
# (iv) variances <=1 and exact tail bound
v=np.einsum('ij,ij->j',M@X1,M@X1)/n
assert (v<=1+1e-12).all() and v[3]<1e-20
for vj in v:
    for t in np.linspace(0,6,121):
        tail=2*stats.norm.sf(t/np.sqrt(vj)) if vj>1e-20 else 0.
        assert tail<=np.exp(-t*t/2)+1e-15
# (v) size, and failure without the normalisation
N=200000; Z=rng.normal(size=(N,n)); RZ=Z@M
for al in (.01,.05,.3,.9):
    c=np.sqrt(2*np.log(p1/al)); assert (np.abs(RZ@X1).max(1)/np.sqrt(n)>=c).mean()<=al
assert (np.abs(RZ@(10*X1)).max(1)/np.sqrt(n)>=np.sqrt(2*np.log(p1/.05))).mean()>.5
# (vi) pathwise: statistic does not depend on beta0, sigma
for b,s in [(b0,.01),(100*b0,50.)]:
    YY=X0@b+s*Z[:2000]; RR=YY@M
    A=np.abs(RR@X1).max(1)/np.linalg.norm(RR,axis=1); B=np.abs(RZ[:2000]@X1).max(1)/np.linalg.norm(RZ[:2000],axis=1)
    assert np.allclose(A,B,rtol=1e-7)
# (ii) F statistic, full-rank X: projections form equals RSS form, null law F_{p1,n-p}
X1f=rng.normal(size=(n,2)); X=np.hstack([X0,X1f]); P=X@np.linalg.solve(X.T@X,X.T); q=2; p=p0+q
W=Z[:50000]*sig+X0@b0
num=((W@(P-P0))**2).sum(1)/q; den=((W@(np.eye(n)-P))**2).sum(1)/(n-p)
rss=lambda D:((W-W@D)**2).sum(1)
assert np.allclose(num/den,((rss(P0)-rss(P))/q)/(rss(P)/(n-p)))
assert stats.kstest(num/den,stats.f(q,n-p).cdf).pvalue>1e-3
print("PASS MLE, F law, R/sigma=(I-P0)Z, tail bound, size<=alpha, pivotal ratio statistic")
