import numpy as np
from scipy.stats import poisson,chi2
from scipy.optimize import minimize_scalar
from itertools import product
size=1-sum(poisson.pmf(a,1)*poisson.pmf(b,1)*poisson.pmf(c,1) for a,b,c in product(range(6),repeat=3) if a+b+c<=5)
print('size',size)
for th in (1.5,2,3):
    LR=lambda x:np.prod(poisson.pmf(x,th)/poisson.pmf(x,1))
    v={x:LR(np.array(x)) for x in product(range(7),repeat=3)}
    assert min(q for x,q in v.items() if sum(x)>5)>max(q for x,q in v.items() if sum(x)<=5)
    pw=1-sum(np.prod(poisson.pmf(np.array(x),th)) for x in v if sum(x)<=5)
    print('theta1',th,'power',pw,'formula',poisson.sf(5,3*th)); assert abs(pw-poisson.sf(5,3*th))<1e-12
rng=np.random.default_rng(3)
def tl(S1,S2): return 2*(S1*np.log(3*S1/(S1+S2))+S2*np.log(3*S2/(2*(S1+S2))))
for _ in range(20):
    m=int(rng.integers(2,8)); a=rng.uniform(.5,3); y1=rng.poisson(6,m)+1; y2=rng.poisson(9,m)+1
    ll=lambda y,t:poisson.logpmf(y,t).sum()
    mx=lambda f:-minimize_scalar(lambda u:-f(np.exp(u)),bounds=(-6,6),method='bounded',options={'xatol':1e-10}).fun
    num=mx(lambda l:ll(y1,l))+mx(lambda l:ll(y2,l)); den=mx(lambda l:ll(y1,l*a)+ll(y2,2*l*a))
    assert abs(2*(num-den)-tl(y1.sum(),y2.sum()))<1e-6
print('closed form for 2 log Lambda agrees with numerical maximisation')
s=tl(rng.poisson(100,10**6),rng.poisson(200,10**6))
print('null P(2logL>3.84),(>10.83):',(s>3.8415).mean(),(s>10.828).mean(),' p-value of 15.67:',chi2.sf(15.67,1))
print('true F1(3),F3(5),F3(6),F5(3),F4(3):',[round(poisson.cdf(k,t),4) for k,t in((3,1),(5,3),(6,3),(3,5),(3,4))])
