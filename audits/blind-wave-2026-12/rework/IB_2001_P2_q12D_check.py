import numpy as np, math
from scipy.stats import chi2
from scipy.special import xlogy
from scipy.optimize import minimize
rng=np.random.default_rng(0)
print('chi2_6 upper 5%,1%,0.1%:',chi2.ppf([.95,.99,.999],6),' P(chi2_6>=27.3)=',chi2.sf(27.3,6))
# LR formula against direct numerical maximisation
for _ in range(20):
    x=rng.poisson(8,7)+1
    ll=lambda l:-np.sum(-np.exp(l)+x*l)
    full=-minimize(ll,np.zeros(7),method='BFGS',options={'gtol':1e-8}).fun
    nul=-minimize(lambda l:ll(np.full(7,l[0])),[0.],method='BFGS').fun
    assert abs(2*(full-nul)-2*np.sum(xlogy(x,x/x.mean())))<1e-5
for lam in(2,10,100,1000):
    x=rng.poisson(lam,(400000,7)); m=x.mean(1,keepdims=True); ok=m[:,0]>0; x,m=x[ok],m[ok]
    D=((x-m)**2).sum(1)/m[:,0]; W=2*xlogy(x,x/m).sum(1)
    print('lam',lam,'mean|W-D|',abs(W-D).mean().round(4),'P(D>12.59)',(D>12.59).mean(),'P(D>=27.3)',(D>=27.3).mean())
# exact null tail given the total N (multinomial), all N up to 60: dynamic programme on sum of squares
worst=0
for N in range(1,61):
    dp={(0,0):1.0}
    for i in range(7):
        nd={}
        for (s,q),p in dp.items():
            for k in range(N-s+1) if i<6 else [N-s]:
                key=(s+k,q+k*k); nd[key]=nd.get(key,0)+p/math.factorial(k)
        dp=nd
    c=math.factorial(N)/7**N
    tail=c*sum(p for (s,q),p in dp.items() if 7*q/N-N>=27.3-1e-9)
    if tail>worst: worst,arg=tail,N
print('largest exact conditional P(D>=27.3 | sum=N), N<=60:',worst,'at N =',arg); print('OK')
