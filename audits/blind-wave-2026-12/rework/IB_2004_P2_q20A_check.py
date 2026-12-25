import sympy as sp, numpy as np
A=sp.Matrix([[1,2],[-3,1],[1,3],[4,1]]); b=sp.Matrix([3,0,-1,2])
x=sp.Matrix([sp.Rational(40,123),sp.Rational(25,123)])
print("A^T A",(A.T*A).tolist(),"A^T b",list(A.T*b),"residual",list(A*x-b))
assert A.T*(A*x-b)==sp.zeros(2,1) and A.rank()==2
An,bn=np.array(A,float),np.array(b,float).ravel()
s,res,*_=np.linalg.lstsq(An,bn,rcond=None); print("lstsq",s,"min |r|^2",res, "exact",(A*x-b).dot(A*x-b))
assert np.allclose(s,[40/123,25/123])
from scipy.optimize import minimize
q=minimize(lambda v:np.sum((An@v-bn)**2),[5,-5],tol=1e-12); assert np.allclose(q.x,s,atol=1e-5)
# rank-deficient: any solution of the normal equations is a minimiser
rng=np.random.default_rng(0); R=rng.normal(size=(5,2))@rng.normal(size=(2,4)); c=rng.normal(size=5)
y=np.linalg.pinv(R)@c; k=np.linalg.svd(R)[2][3]; y2=y+3*k
assert np.allclose(R.T@(R@y2-c),0,atol=1e-9)
assert all(np.linalg.norm(R@v-c)>=np.linalg.norm(R@y2-c)-1e-12 for v in rng.normal(size=(2000,4)))
print("all ok")
