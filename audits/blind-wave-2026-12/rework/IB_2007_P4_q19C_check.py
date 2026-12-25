import numpy as np
from scipy import stats, optimize
rng=np.random.default_rng(2)
x=np.array([-3,-1,-.5,1.5,3.]);n=len(x);assert x.sum()==0
Sxx=(x**2).sum();a,b,s=1.,.7,2.
# estimates against direct optimisation of likelihood
y=a+b*x+rng.normal(0,s,n)
f=lambda p:.5*n*p[2]+.5*np.sum((y-p[0]-p[1]*x)**2)*np.exp(-p[2])
r=optimize.minimize(f,[0,0,0],tol=1e-12)
ah,bh=y.mean(),x@y/Sxx;vh=np.mean((y-ah-bh*x)**2)
assert np.allclose([r.x[0],r.x[1],np.exp(r.x[2])],[ah,bh,vh],atol=1e-3)
assert np.isclose(n*vh,(y**2).sum()-n*ah**2-(x@y)**2/Sxx)
N=400000
Y=a+b*x+rng.normal(0,s,(N,n));A=Y.mean(1);B=Y@x/Sxx;V=((Y-A[:,None]-B[:,None]*x)**2).mean(1)
print("cov(A,B)*..",np.cov(A,B).round(4),"expected diag",s*s/n,s*s/Sxx)
assert np.allclose(np.cov(A,B),np.diag([s*s/n,s*s/Sxx]),atol=.01)
assert stats.kstest(n*V/s**2,stats.chi2(n-2).cdf).statistic<.004
u=[n**.5*(A-a)/s,Sxx**.5*(B-b)/s];med=np.median(V)
for i in (0,1):
  assert stats.kstest(u[i],'norm').statistic<.004
  assert abs(np.corrcoef(u[i]**2,V)[0,1])<.01
assert abs(np.mean((u[0]<0)&(u[1]<0)&(V<med))-.125)<.003
print("E[n/(n-2) V]",n/(n-2)*V.mean(),"target",s*s);assert abs(n/(n-2)*V.mean()-s*s)<.03
T=np.sqrt(n-2)*(A-a)/np.sqrt(V);size=np.mean(abs(T)>stats.t.ppf(.975,n-2));print("size",size);assert abs(size-.05)<.002
# LR identity: constrained fit numerically
a0=.2
r0=optimize.minimize(lambda p:.5*n*p[1]+.5*np.sum((y-a0-p[0]*x)**2)*np.exp(-p[1]),[0,0],tol=1e-12)
t=np.sqrt(n-2)*(ah-a0)/np.sqrt(vh)
assert abs(2*(r0.fun-r.fun)-n*np.log(1+t*t/(n-2)))<1e-5
print("ALL PASS")
