import numpy as np
from math import factorial
from scipy.stats import chi2, poisson
from scipy.optimize import minimize
from scipy.special import xlogy
x=np.array([3,5,1,6,5]);n=5;m=x.mean()
G=lambda x:2*xlogy(x,x/x.mean()).sum(); X=lambda x:((x-x.mean())**2).sum()/x.mean()
# numerical maximisation of both likelihoods, no use of the closed form
nll=lambda l:-poisson.logpmf(x,np.exp(l)).sum()
l1=-minimize(nll,np.zeros(5),tol=1e-12).fun; l0=-minimize(lambda t:nll(np.full(5,t[0])),[0.],tol=1e-12).fun
print("2log ratio numeric",2*(l1-l0),"formula",G(x),"quadratic",X(x)); assert abs(2*(l1-l0)-G(x))<1e-6
for t in (G(x),X(x)): print("p chi2_4",chi2.sf(t,4))
print("5%,10% points",chi2.ppf([.95,.9],4))
# approximation error is of cubic order in the deviations
d=np.array([1,-2,3,-1,-1.])
for e in (1,.1,.01): y=100+10*e*d; print(e,G(y),X(y),(G(y)-X(y))/e**3)
# exact p-values given the total 20 (multinomial, equal cells)
pG=pX=tot=0
for a in range(21):
  for b in range(21-a):
    for c in range(21-a-b):
      for e in range(21-a-b-c):
        y=np.array([a,b,c,e,20-a-b-c-e]);w=factorial(20)/np.prod([float(factorial(k)) for k in y])/5**20
        tot+=w
        if G(y)>=G(x)-1e-9:pG+=w
        if X(y)>=X(x)-1e-9:pX+=w
print("total",tot,"exact conditional p: LR",pG,"quadratic",pX)
