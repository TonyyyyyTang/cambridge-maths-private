import numpy as np
from scipy import stats
from scipy.optimize import brentq
f=[53,32,12,2,1,0,0]; N=6*sum(f); s=sum(i*c for i,c in enumerate(f)); p=s/N
print("mixes",sum(f),"blocks",N,"failures",s,"phat",p); assert (sum(f),N,s)==(100,600,66)
z=stats.norm.ppf(.975); se=(p*(1-p)/N)**.5
print("se",se,"Wald",p-z*se,p+z*se)
g=lambda q:(p-q)**2-z*z*q*(1-q)/N
print("score interval",brentq(g,1e-6,p),brentq(g,p,.9))
lo=brentq(lambda q:stats.binom.sf(s-1,N,q)-.025,1e-6,p); hi=brentq(lambda q:stats.binom.cdf(s,N,q)-.025,p,.9)
print("exact (Clopper-Pearson)",lo,hi)
# unbiasedness, variance, and coverage computed exactly from the binomial law at several p
k=np.arange(N+1)
for q in (.05,.085,.11,.135):
    w=stats.binom.pmf(k,N,q); e=k/N
    assert abs((w*e).sum()-q)<1e-12 and abs((w*(e-q)**2).sum()-q*(1-q)/N)<1e-12
    c=w[abs(e-q)<=z*np.sqrt(e*(1-e)/N)].sum(); print("p",q,"Wald coverage",round(c,4)); assert .93<c<.965
print("fitted counts",np.round(100*stats.binom.pmf(range(7),6,p),1)); print("ALL OK")
