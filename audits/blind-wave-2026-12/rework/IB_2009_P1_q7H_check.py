import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(1)
n,p,s=9,3,.8; X=rng.normal(size=(n,p)); b=np.array([1.,-2.,.5])
Y=X@b+s*rng.normal(size=n); bh=np.linalg.solve(X.T@X,X.T@Y)
# maximise the full likelihood numerically over (beta, log sigma)
nll=lambda t:n*t[p]+np.sum((Y-X@t[:p])**2)/2/np.exp(2*t[p])
r=minimize(nll,np.zeros(p+1),method='BFGS',options={'gtol':1e-9})
print('numerical MLE',r.x[:p],'formula',bh); assert np.allclose(r.x[:p],bh,atol=1e-5)
N=400000; Ys=X@b+s*rng.normal(size=(N,n)); B=np.linalg.solve(X.T@X,X.T@Ys.T).T
se=B.std(0)/np.sqrt(N); z=(B.mean(0)-b)/se; print('mean',B.mean(0),'z',z); assert (abs(z)<4).all()
print('PASS')
