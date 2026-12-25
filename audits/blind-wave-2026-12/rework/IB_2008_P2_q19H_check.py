import sympy as sp, numpy as np
from math import comb
from scipy import optimize, stats
s,t,a,b=sp.symbols('s t a b')
phi=(1-a-b)/(1-a*s-b*t)
assert sp.simplify(sp.diff(phi,s).subs({s:1,t:1})-a/(1-a-b))==0
for x in range(4):
  for y in range(4):
    c=sp.diff(phi,s,x,t,y).subs({s:0,t:0})/(sp.factorial(x)*sp.factorial(y))
    assert sp.simplify(c-(1-a-b)*sp.binomial(x+y,x)*a**x*b**y)==0
rng=np.random.default_rng(1); A,B=.3,.45
def samp(size):
  N=rng.geometric(1-A-B,size)-1; X=rng.binomial(N,A/(A+B)); return X,N-X
X,Y=samp(25); mx,my=X.mean(),Y.mean()
nll=lambda q: 1e9 if min(q)<=0 or sum(q)>=1 else -(np.log(1-sum(q))+mx*np.log(q[0])+my*np.log(q[1]))
o=optimize.minimize(nll,[.2,.2],method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-13))
print("MLE numeric",o.x,"formula",mx/(1+mx+my),my/(1+mx+my)); assert np.allclose(o.x,[mx/(1+mx+my),my/(1+mx+my)],atol=1e-6)
for n in (1,2,5,20,100):   # total ~ NegBin(n,1-A-B)
  k=np.arange(6000); w=stats.nbinom.pmf(k,n,1-A-B); T=(w*k/(n+k)).sum()
  # independent exact E[alpha-hat] from the bivariate pmf for n=1
  extra=''
  if n==1: extra=sum((1-A-B)*comb(i+j,i)*A**i*B**j*i/(1+i+j) for i in range(150) for j in range(150))
  print(n,"E(ah+bh)=",T,"< ",A+B," E(ah)=",T*A/(A+B),"<",A,extra); assert T<A+B
  if n==1: assert abs(extra-T*A/(A+B))<1e-9
X,Y=samp(10**6); c=np.cumsum(X)/(np.arange(1,10**6+1)+np.cumsum(X+Y)); print("path",c[[99,9999,999999]])
