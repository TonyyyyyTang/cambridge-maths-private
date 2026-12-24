import numpy as np
from scipy.stats import norm,chi2
from scipy.optimize import minimize
rng=np.random.default_rng(0); m,n=4,7
X=rng.normal(.3,1,m); Y=rng.normal(-.5,1,n); xb,yb=X.mean(),Y.mean()
nl=lambda l,u:((X-l)**2).sum()/2+((Y-u)**2).sum()/2
full=minimize(lambda p:nl(*p),[0,0],tol=1e-12).fun; pool=minimize(lambda p:nl(p[0],p[0]),[0],tol=1e-12).fun
assert abs(2*(nl(0,0)-full)-(m*xb**2+n*yb**2))<1e-7
assert abs(2*(pool-full)-m*n/(m+n)*(xb-yb)**2)<1e-7
for a in np.concatenate([10.**-np.arange(1,12),[.2,.5,.9,.99,.999]]):
    assert norm.isf(a/2)**2<chi2.isf(a,2); assert abs(chi2.isf(a,2)+2*np.log(a))<1e-6
N=10**6
for a in (.05,.3):
    for l,u in ((0,0),(1,1),(.8,-.4)):
        x=l+rng.normal(size=N)/m**.5; y=u+rng.normal(size=N)/n**.5
        A=m*x*x+n*y*y>chi2.isf(a,2); B=np.sqrt(m*n/(m+n))*abs(x-y)>norm.isf(a/2)
        print("alpha",a,"lam,mu",(l,u),"P(rej a)",A.mean(),"P(rej b)",B.mean(),"P(b rejects, a not)",(B&~A).mean()); assert (B&~A).any()
print("OK")
