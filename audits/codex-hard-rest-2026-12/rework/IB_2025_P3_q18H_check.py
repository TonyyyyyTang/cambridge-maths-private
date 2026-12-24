import sympy as sp, numpy as np
l,n=sp.symbols('lambda n',positive=True); k=sp.symbols('k',integer=True,nonnegative=True)
def E(p,mu):   # exact Poisson expectation of polynomial p(k) via Stirling/factorial moments
    p=sp.Poly(p,k); return sp.expand(sum(c*sum(sp.functions.combinatorial.numbers.stirling(m[0],j)*mu**j for j in range(m[0]+1)) for m,c in p.terms()))
g=k*(k-1)
assert E(g,l)==l**2 and sp.expand(E(g,n*l)/n**2)==l**2
v1=sp.expand(E(g**2,l)-l**4); v2=sp.expand(E(g**2,n*l)/n**4-l**4)
print("var qtilde",v1,"  var qhat",v2)
assert sp.expand(v1-4*l**3-2*l**2)==0 and sp.expand(v2-4*l**3/n-2*l**2/n**2)==0
# conditional expectation computed by brute force (n=3, joint pmf, arbitrary rate cancels)
from itertools import product
from math import factorial
from fractions import Fraction as F
for t in range(0,9):
    num=den=F(0)
    for a in product(range(t+1),repeat=3):
        if sum(a)==t:
            w=F(1,factorial(a[0])*factorial(a[1])*factorial(a[2])); den+=w; num+=w*a[0]*(a[0]-1)
    assert num/den==F(t*(t-1),9)
r=np.random.default_rng(1); X=r.poisson(1.7,(10**6,4)); T=X.sum(1)
a=X[:,0]*(X[:,0]-1); b=T*(T-1)/16
print("MC q=2.89:",a.mean(),b.mean(),"vars",a.var(),b.var(),"theory",4*1.7**3+2*1.7**2,1.7**3+2*1.7**2/16)
print("ok")
