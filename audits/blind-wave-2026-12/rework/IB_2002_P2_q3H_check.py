import numpy as np
from math import factorial
from scipy import stats
rng=np.random.default_rng(2); n,r0,al,N=5,1.6,.05,400000
c=stats.chi2(2*n).isf(al)/(2*r0)
W=lambda r:sum(np.exp(-r*c)*(r*c)**j/factorial(j) for j in range(n))
print("size",W(r0)); assert abs(W(r0)-al)<1e-12
G=rng.exponential(1,(N,n))
# competitors of size alpha: reject for large max, large min, small sample-mean (wrong tail)
cm=-np.log(1-(1-al)**(1/n))/r0; ci=-np.log(al)/(n*r0); cl=stats.chi2(2*n).ppf(al)/(2*r0)
for r in(.3,.6,.9,1.3,1.6):
    Y=G/r; e=np.mean(Y.sum(1)>c); a=[np.mean(Y.max(1)>cm),np.mean(Y.min(1)>ci),np.mean(Y.sum(1)<cl)]
    print(r,"formula",round(W(r),4),"chi2",round(stats.chi2(2*n).sf(r/r0*stats.chi2(2*n).isf(al)),4),"MC",round(e,4),"other tests",np.round(a,4))
    assert abs(e-W(r))<4e-3 and max(a)<W(r)+4e-3
print("OK")
