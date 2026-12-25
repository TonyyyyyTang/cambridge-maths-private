import itertools, math
from mpmath import mp, mpf, log, factorial, nsum
mp.dps=25
f=lambda x,t:(-log(t))**x*t/factorial(x)
for n in(2,3):
  for t in(mpf('.3'),mpf('.8')):
    K=40 if n==2 else 28; m1=m2=mpf(0); e1=mpf(0); num={}; den={}
    for xs in itertools.product(range(K),repeat=n):
        p=mpf(1)
        for v in xs:p*=f(v,t)
        T=sum(xs); h=(1-mpf(1)/n)**T; m1+=p*h; m2+=p*h*h; e1+=p*(xs[0]==0)
        if T<6: den[T]=den.get(T,0)+p; num[T]=num.get(T,0)+p*(xs[0]==0)
    v=m2-m1**2
    assert abs(m1-t)<1e-12 and abs(e1-t)<1e-12 and abs(v-(t**(2-mpf(1)/n)-t*t))<1e-12 and v<t-t*t
    assert all(abs(num[T]/den[T]-(1-mpf(1)/n)**T)<1e-15 for T in den)
    print("n",n,"theta",mp.nstr(t,3),"E",mp.nstr(m1,10),"Var hat",mp.nstr(v,10),"Var tilde",mp.nstr(t-t*t,10),"CRLB",mp.nstr(-t*t*log(t)/n,10))
print("P(X1=0|T)=(1-1/n)^T verified by enumeration")
