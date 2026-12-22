import sympy as sp
n,k=sp.symbols('n k',positive=True,integer=True); t,e=sp.symbols('t e',positive=True)
# (iii) truncations of (1/k): the tail sup is 1/(N+1) -> 0, though 1/k is never 0
N=sp.symbols('N',positive=True,integer=True)
assert sp.limit(1/(N+1),N,sp.oo)==0
for M in range(1,50):
    assert max(sp.Rational(1,j) for j in range(M+1,M+200))==sp.Rational(1,M+1)
# (vii) f_n(t)=min(1,n|t-1/2|), n>=2: f_n(1/2)=0 and ||1-f_n||_1=1/n
for m in range(2,12):
    f=sp.Piecewise((m*(sp.Rational(1,2)-t),t<=sp.Rational(1,2)),(m*(t-sp.Rational(1,2)),True))
    h=sp.Rational(1,2)
    I=sp.integrate(1-m*(h-t),(t,h-sp.Rational(1,m),h))+sp.integrate(1-m*(t-h),(t,h,h+sp.Rational(1,m)))
    assert f.subs(t,h)==0 and I==sp.Rational(1,m)
# (v)-(viii) not open: constant function e is at distance e from 0 in both norms and outside each set
assert sp.integrate(e,(t,0,1))==e and e!=0
# (vi),(viii): |int f - int g| <= ||f-g||_1 <= ||f-g||_inf on random polynomials
import random, numpy as np
random.seed(2); T=np.linspace(0,1,20001)
for _ in range(200):
    p=np.polyval([random.uniform(-3,3) for _ in range(6)],T)
    tr=lambda v: float(np.sum((v[1:]+v[:-1])/2)*(T[1]-T[0]))
    assert abs(tr(p))<=tr(abs(p))+1e-12<=np.max(abs(p))+2e-12
print("PASS witnesses for (iii),(v)-(viii): truncation tail 1/(N+1), notch distance 1/n, constant e, integral bounds")
