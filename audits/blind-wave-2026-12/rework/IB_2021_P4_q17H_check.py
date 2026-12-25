from sympy import *
import numpy as np
from scipy import stats, integrate as si, optimize
t,w,z=symbols('theta w theta0')
for n in(1,2,5):
    E=lambda f:sum(binomial(n,k)*t**k*(1-t)**(n-k)*f(Rational(k,n)) for k in range(n+1))
    assert expand(E(lambda q:(q-t)**2)-t*(1-t)/n)==0
    assert expand(E(lambda q:(w*q+(1-w)*z-t)**2)-w**2*t*(1-t)/n-(1-w)**2*(t-z)**2)==0
for n,k,a,b in((5,2,1,1),(7,0,2.5,1.3),(4,4,1,3),(10,3,4,2)):   # minimise posterior expected loss directly
    risk=lambda c:si.quad(lambda u:u**(k+a-1)*(1-u)**(n-k+b-1)*(u-c)**2,0,1,epsabs=1e-14)[0]*1e3
    c=optimize.minimize_scalar(risk,bounds=(0,1),method='bounded',options={'xatol':1e-10}).x
    W=n/(n+a+b); assert abs(c-(k+a)/(n+a+b))<1e-5 and abs(c-(W*k/n+(1-W)*a/(a+b)))<1e-5
T=np.linspace(0,1,2001)
for n in(1,2,3,4,9,25,100):   # g_{w,1/2} from the exact binomial expectation
    ks=np.arange(n+1);P=np.array([stats.binom.pmf(ks,n,u) for u in T]); ok=[]
    for v in np.linspace(-1.5,2.5,4001):
        r=(P*(v*ks/n+(1-v)/2-T[:,None])**2).sum(1).max()
        if r<=1/(4*n)*(1+1e-9): ok.append(v)
    ok=np.array(ok); assert abs(ok[0]-(1-1/np.sqrt(n)))<1.1e-3 and abs(ok[-1]-1)<1e-9 and len(ok)==round((ok[-1]-ok[0])/1e-3)+1
    print("n",n,"range",ok[0].round(3),ok[-1].round(3),"predicted",round(1-n**-.5,4),1)
print("17H: MSE formulas, Bayes estimators and range of w confirmed")
