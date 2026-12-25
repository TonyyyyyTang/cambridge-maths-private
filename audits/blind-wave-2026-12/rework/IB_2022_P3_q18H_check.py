import numpy as np
from scipy import stats, optimize
rng=np.random.default_rng(1)
n,p=10,3
X=rng.normal(size=(n,p)); A=rng.normal(size=(n,n)); S0=A@A.T+np.eye(n); W=np.linalg.inv(S0)
beta=np.array([1.,-2,.5]); s2=1.7; Lc=np.linalg.cholesky(S0)
Y=X@beta+np.sqrt(s2)*Lc@rng.normal(size=n)
C=np.linalg.solve(X.T@W@X,X.T@W); bh=C@Y; r=Y-X@bh; sh=r@W@r/n
# (a) direct maximisation of the Gaussian log density
def nll(q): return -stats.multivariate_normal.logpdf(Y,X@q[:p],np.exp(q[p])*S0)
best=min((optimize.minimize(nll,rng.normal(size=p+1),method='BFGS') for _ in range(5)),key=lambda o:o.fun)
print("MLE numeric-formula max diff",np.abs(np.r_[best.x[:p],np.exp(best.x[p])]-np.r_[bh,sh]).max())
assert np.abs(np.r_[best.x[:p],np.exp(best.x[p])]-np.r_[bh,sh]).max()<1e-3
# (b) Monte Carlo mean and covariance
N=400000; E=np.sqrt(s2)*rng.normal(size=(N,n))@Lc.T; B=(X@beta+E)@C.T
V=s2*np.linalg.inv(X.T@W@X)
print("mean err",np.abs(B.mean(0)-beta).max(),"cov rel err",np.abs(np.cov(B.T)-V).max()/np.abs(V).max())
assert np.abs(np.cov(B.T)-V).max()/np.abs(V).max()<.02
# (c) random linear unbiased estimators: covariance difference is PSD
Q=np.eye(n)-X@np.linalg.pinv(X); m=1e9
for _ in range(300):
    L=np.linalg.pinv(X)+rng.normal(size=(p,n))@Q
    assert np.allclose(L@X,np.eye(p)); m=min(m,np.linalg.eigvalsh(s2*L@S0@L.T-V).min())
print("min eigenvalue of Cov(LY)-Cov(bhat):",m); assert m>-1e-9
# (d) simulated size and power
X1,X2=X[:5],X[5:]; k=n//2-p; R=lambda Z:np.eye(5)-Z@np.linalg.pinv(Z)
def T(s1,s2_):
    Y1=X1@beta+np.sqrt(s1)*rng.normal(size=(N,5)); Y2=X2@beta+np.sqrt(s2_)*rng.normal(size=(N,5))
    return ((Y1@R(X1))**2).sum(1)/((Y2@R(X2))**2).sum(1)
c=stats.f.ppf(.05,k,k); t0=T(2.,2.); t1=T(1.,6.)
print("KS dist to F:",stats.kstest(t0,stats.f(k,k).cdf).statistic,"size",(t0<c).mean(),"power",(t1<c).mean(),"theory",stats.f.cdf(6*c,k,k))
assert abs((t0<c).mean()-.05)<.002 and abs((t1<c).mean()-stats.f.cdf(6*c,k,k))<.004
assert np.isclose(c,1/stats.f.ppf(.95,k,k)); print("OK")
