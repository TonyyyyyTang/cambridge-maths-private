import numpy as np, sympy as sp
from scipy import stats, optimize
rng=np.random.default_rng(1)
# (a) numerical MLE against the formulae
X=rng.normal(size=7)*2; Y=1.3*X+0.8*rng.normal(size=7); S=X@X
nll=lambda p:0.5*len(X)*p[1]+0.5*np.exp(-p[1])*((Y-p[0]*X)**2).sum()
r=optimize.minimize(nll,[0,0],method='BFGS',options={'gtol':1e-9})
bh=X@Y/S; s2=((Y-bh*X)**2).mean()
assert abs(r.x[0]-bh)<1e-5 and abs(np.exp(r.x[1])-s2)<1e-5; print('MLE ok',bh,s2)
# (a),(b) independence proxies, chi2_{n-1} law, coverage
n=5;X=np.array([.3,-1,2,.7,1.5]);S=X@X;N=400000;b0,sg=-.7,1.9
Y=b0*X+sg*rng.normal(size=(N,n)); B=Y@X/S; V=((Y-B[:,None]*X)**2).mean(1)
print('corr(b,V), corr(b^2,V):',np.corrcoef(B,V)[0,1],np.corrcoef((B-b0)**2,V)[0,1])
assert abs(np.corrcoef(B,V)[0,1])<.006 and abs(np.corrcoef((B-b0)**2,V)[0,1])<.006
print('KS chi2_{n-1}',stats.kstest(n*V[:20000]/sg**2,'chi2',args=(n-1,)).pvalue)
for a in(.05,.2):
    h=stats.t.ppf(1-a/2,n-1)*np.sqrt(n*V/((n-1)*S)); c=(abs(B-b0)<=h).mean(); print('coverage',1-a,c); assert abs(c-1+a)<.003
# (c) constrained minimum of sum c_i^2 with sum c_i X_i=1
res=optimize.minimize(lambda c:c@c,np.ones(n),constraints={'type':'eq','fun':lambda c:c@X-1},tol=1e-12)
assert np.allclose(res.x,X/S,atol=1e-5) and abs(res.fun-1/S)<1e-8; print('BLUE ok')
# (d) identity 1-b*beta = n*sigma2hat/Syy = n*s2hat/Sxx
x=sp.symbols('x1:4');y=sp.symbols('y1:4')
xx=sum(i*i for i in x);yy=sum(i*i for i in y);xy=sum(i*j for i,j in zip(x,y))
be=xy/xx;b=xy/yy
assert sp.simplify(1-b*be-sum((j-be*i)**2 for i,j in zip(x,y))/yy)==0
assert sp.simplify(1-b*be-sum((i-b*j)**2 for i,j in zip(x,y))/xx)==0
print('(d) identities ok')
