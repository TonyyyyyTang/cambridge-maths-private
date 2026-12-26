import numpy as np
from scipy.stats import kstest, chi2
rng=np.random.default_rng(0);n,p,s=9,3,1.4
X=rng.normal(size=(n,p));b=np.array([1,-2,.5]);G=np.linalg.inv(X.T@X);A=G@X.T
K=rng.normal(size=(p,n));C=A+K@(np.eye(n)-X@A)     # general C with CX=I
assert np.allclose(C@X,np.eye(p)); assert np.allclose((A-C)@A.T,0); print("CX=I and (A-C)A^T=0; |A-C|=",np.linalg.norm(A-C).round(3))
y=X@b; e=rng.normal(size=n)*s; assert np.allclose(np.linalg.lstsq(X,y+e,rcond=None)[0],A@(y+e))
Y=y+s*rng.normal(size=(200000,n));B=Y@A.T;D=B-Y@C.T;R=((Y-B@X.T)**2).sum(1)/s**2
print("mean betahat",B.mean(0).round(3));print("max |cov-s^2 G|",abs(np.cov(B.T)-s*s*G).max().round(4))
print("RSS/s^2 mean,var",R.mean().round(3),R.var().round(3),"expect",n-p,2*(n-p),"KS p",kstest(R[:20000],chi2(n-p).cdf).pvalue.round(3))
c=np.corrcoef(np.hstack([B,D]).T)[:p,p:];c2=np.corrcoef(np.hstack([(B-b)**2,D**2]).T)[:p,p:]
print("max |corr(betahat,diff)|",abs(c).max().round(4),"of squares",abs(c2).max().round(4)); assert abs(c).max()<.01 and abs(c2).max()<.01 and abs(R.mean()-(n-p))<.05
