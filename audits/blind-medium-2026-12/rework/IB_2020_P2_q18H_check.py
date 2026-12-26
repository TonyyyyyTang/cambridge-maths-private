import numpy as np
from scipy.optimize import minimize
g=np.random.default_rng(1); eq=0
for t in range(300):
    p=g.integers(2,6); n=p+g.integers(0,6); X=g.normal(size=(n,p)); Z=X[:,:-1]; s2=1.7
    # estimator matrices built from normal equations / KKT system, not from the claimed covariances
    A=np.linalg.solve(X.T@X,X.T)
    c=np.eye(p)[-1:]; K=np.block([[X.T@X,c.T],[c,np.zeros((1,1))]])
    B=np.linalg.solve(K,np.vstack([X.T,np.zeros((1,n))]))[:p]
    C=np.zeros((p,p)); C[:-1,:-1]=np.linalg.inv(Z.T@Z)
    assert np.allclose(A@A.T,np.linalg.inv(X.T@X)) and np.allclose(B@B.T,C)
    P=X@A; Q=Z@np.linalg.pinv(Z)
    assert np.linalg.eigvalsh(P-Q).min()>-1e-9
    assert np.linalg.eigvalsh(s2*(A@A.T-B@B.T)).min()>-1e-8*np.linalg.norm(A@A.T)
    x=g.normal(size=p); u=np.linalg.lstsq(X.T,x,rcond=None)[0]
    assert np.allclose(X.T@u,x) and np.isclose(x@A@A.T@x,u@P@u) and np.isclose(x@B@B.T@x,u@Q@u)
    if t<10:
        Y=g.normal(size=n); S=lambda b:((Y-X@b)**2).sum()
        assert abs(minimize(S,np.zeros(p)).fun-S(A@Y))<1e-6
        assert abs(minimize(lambda b:S(np.r_[b,0]),np.zeros(p-1)).fun-S(B@Y))<1e-6
print("PASS")
