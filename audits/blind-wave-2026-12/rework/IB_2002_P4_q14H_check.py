import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(3)
def sol(p,s,b):
    """maximal feasible k from the equal-derivative system"""
    best=None;feas=[]
    for k in range(1,len(p)+1):
        r=np.sqrt(p[:k]*s[:k]); x=np.zeros(len(p)); x[:k]=r*(b+s[:k].sum())/r.sum()-s[:k]
        ok=x.min()>=-1e-12; feas.append(ok)
        if ok: best=(k,x)
    assert all(not feas[i+1] or feas[i] for i in range(len(p)-1)) # initial segment
    return best
V=lambda x,p,s:(p*x/(s+x)).sum()
for t in range(150):
    n=rng.integers(1,6); p=rng.dirichlet(np.ones(n)); s=rng.uniform(.1,3,n)
    o=np.argsort(-p/s);p,s=p[o],s[o]; b=rng.uniform(.01,5)
    k,x=sol(p,s,b); v=V(x,p,s)
    Y=rng.dirichlet(np.ones(n)*.5,20000)*b
    assert (p*Y/(s+Y)).sum(1).max()<=v+1e-10
    r=minimize(lambda y:-V(y,p,s),np.full(n,b/n),bounds=[(0,None)]*n,constraints={'type':'eq','fun':lambda y:y.sum()-b},method='SLSQP',options={'ftol':1e-13,'maxiter':500})
    assert abs(-r.fun-v)<1e-6, (-r.fun,v)
# small b with ties
for t in range(200):
    n=5;m=rng.integers(1,5); s=rng.uniform(.1,3,n); ratio=np.r_[np.full(m,2.),np.sort(rng.uniform(.1,1.9,n-m))[::-1]]
    p=ratio*s; p/=p.sum(); S=s[:m].sum(); b0=S*(np.sqrt((p[0]/s[0])/(p[m]/s[m]))-1)
    k,x=sol(p,s,.999*b0); assert np.allclose(x,np.r_[s[:m]*.999*b0/S,np.zeros(n-m)])
    b=.999*b0; assert abs(V(x,p,s)-b*p[:m].sum()/(b+S))<1e-12
    k,x=sol(p,s,1.001*b0); assert k>m and x[m]>0       # threshold b0 is sharp
    # Monte-Carlo free payout expectation: (b+sum s)*V
# s_i=0: supremum not attained
p=np.array([.5,.5]);f=lambda e:.5+.5*(1-e)/(1+1-e)
print("s=(0,1), b=1, x1=eps:",[f(e) for e in(.1,.01,.001)],"-> .75; at x1=0 value",.25)
print("all q14H checks passed")
