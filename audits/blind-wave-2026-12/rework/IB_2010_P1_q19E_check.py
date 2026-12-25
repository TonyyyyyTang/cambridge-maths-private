import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(0)
x=np.array([1.,-2.,.5,3.,0.]); beta,sig=1.3,.8; S=x@x
Y=beta*x+sig*rng.standard_normal(5)
nll=lambda p:5/2*p[1]+((Y-p[0]*x)**2).sum()/(2*np.exp(p[1]))
r=minimize(nll,[0,0],method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-13,maxiter=5000))
print('numerical MLE',r.x[0],'formula',x@Y/S); assert abs(r.x[0]-x@Y/S)<1e-6
N=1_000_000; Ys=beta*x+sig*rng.standard_normal((N,5)); c0=x/S
m0=((Ys@c0-beta)**4).mean(); th0=3*sig**4/S**2
print('4th moment of betahat: MC',m0,'theory',th0); assert abs(m0/th0-1)<.02
for _ in range(4):
    d=rng.standard_normal(5)*.2; d-=x*(d@x)/S; c=c0+d
    est=Ys@c; m=((est-beta)**4).mean(); th=3*sig**4*(c@c)**2
    print('other unbiased: mean',round(est.mean(),4),'MC',round(m,5),'theory',round(th,5))
    assert abs(est.mean()-beta)<.005 and abs(m/th-1)<.02 and m>m0
