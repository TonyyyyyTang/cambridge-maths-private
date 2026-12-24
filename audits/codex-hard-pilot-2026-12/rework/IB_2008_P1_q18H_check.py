import numpy as np
from scipy import stats, optimize
rng=np.random.default_rng(2); n=4;A=.6
ss=lambda x,y,m,k:((x-m)**2).sum()+((y-k)**2).sum()
# statistic by direct constrained maximisation vs closed forms
for _ in range(200):
    x=rng.normal(A,1.5,n);y=rng.normal(0,1.5,n)
    full=optimize.minimize(lambda p:ss(x,y,*p),[0,0]).fun
    h1=optimize.minimize_scalar(lambda m:ss(x,y,m,0)).fun
    h2=optimize.minimize(lambda p:ss(x,y,p[0],0),[A+1],bounds=[(A,None)]).fun
    assert abs(h1-full-n*y.mean()**2)<1e-5
    assert abs(h2-full-n*y.mean()**2-n*max(A-x.mean(),0)**2)<1e-5
print('LR statistics ok')
g=lambda c:stats.norm.sf(np.sqrt(c))+.5*np.exp(-c/2)
N=2000000
for a in(.01,.05,.1):
    c=optimize.brentq(lambda c:g(c)-a,1e-9,60); z=stats.norm.ppf(1-a/2)
    zx,zy=rng.normal(size=(2,N)); out=[]
    for d in(0,.3,1,5): # d=sqrt(n)(mu_X-A)
        out.append((zy**2+np.maximum(-(d+zx),0)**2>c).mean())
    print('alpha',a,'c',round(c,4),'sqrt c',round(c**.5,4),'z',round(z,4),'rej prob d=0,.3,1,5',out,'limit',2*stats.norm.sf(c**.5))
    assert abs(out[0]-a)<.0008 and out==sorted(out,reverse=True) and c>z*z
    assert abs((zy**2>z*z).mean()-a)<.0008
