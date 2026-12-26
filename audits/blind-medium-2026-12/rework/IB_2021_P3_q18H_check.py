import numpy as np
from scipy.stats import ks_2samp
rng=np.random.default_rng(3);n,p,s=16,3,1.3;M=300000
X=rng.normal(size=(n,p))@np.diag([1,2,.6]);b=np.array([.4,-.3,.7]);lam=np.linalg.eigvalsh(X.T@X);A=np.linalg.inv(X.T@X)@X.T
def sim(b):
    Y=X@b+s*rng.normal(size=(M,n));B=Y@A.T;R=((Y-B@X.T)**2).sum(1);return B,R,(B**2).sum(1)/R
B,R,T=sim(b);se=T.std()/M**.5;f=(b@b/s**2+(1/lam).sum())/(n-p-2)
print("E T: simulated",T.mean().round(6),"+-",se.round(6),"formula",f.round(6));assert abs(T.mean()-f)<4*se
print("n sigmahat^2/s^2 mean,var",(R/s**2).mean().round(3),(R/s**2).var().round(3),"expect",n-p,2*(n-p))
print("corr(betahat_j^2,RSS)",[np.corrcoef(B[:,j]**2,R)[0,1].round(4) for j in range(p)]);print("cov err",abs(np.cov(B.T)-s*s*np.linalg.inv(X.T@X)).max().round(5))
_,_,T0=sim(0*b);Q=(rng.chisquare(1,(M,p))/lam).sum(1)/rng.chisquare(n-p,M)
print("H0: KS two-sample p-value",ks_2samp(T0[:50000],Q[:50000]).pvalue.round(3),"means",T0.mean().round(5),Q.mean().round(5));assert ks_2samp(T0[:50000],Q[:50000]).pvalue>.001
