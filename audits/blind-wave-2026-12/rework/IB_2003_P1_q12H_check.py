import numpy as np
from scipy import stats, optimize
m,n=6,21;N=m+n
def ll(u,v,A,B): return -m/2*u-A/2*np.exp(-u)-n/2*v-B/2*np.exp(-v)
def loglam(A,B):   # direct numerical maximisation, sigma_x^2=exp(v+d), d>=0
    big=-min(optimize.minimize(lambda w:-ll(w[0]+w[1],w[0],A,B),[np.log(B/n),d0],bounds=[(None,None),(0,None)]).fun for d0 in(0.,1.))
    return big+optimize.minimize_scalar(lambda u:-ll(u,u,A,B),bounds=(-6,8),method='bounded').fun
def formula(A,B):
    if A/m<=B/n: return 0.
    return N/2*np.log((A+B)/N)-m/2*np.log(A/m)-n/2*np.log(B/n)
for A,B in((30,40),(5,40),(11,40),(12,40),(80,40),(27.1,40)):
    assert abs(loglam(A,B)-formula(A,B))<1e-5,(A,B,loglam(A,B),formula(A,B))
r=np.linspace(m/n+1e-6,20,5000); assert np.all(np.diff([formula(t,1.) for t in r])>0)
F=(30/5)/(40/20); assert F==3
c=stats.f.ppf(.95,5,20); rng=np.random.default_rng(1)
x=rng.normal(3,2,(200000,m));y=rng.normal(-1,2,(200000,n))
fs=x.var(1,ddof=1)/y.var(1,ddof=1); size=np.mean(fs>2.71); assert abs(size-.05)<.002
print("12H: F=3, crit",round(c,4),"p",round(stats.f.sf(3,5,20),4),"simulated size at 2.71:",size,"log Lambda",round(formula(30,40),4),"threshold logLambda",round(formula(2.71*5*2,40),4))
