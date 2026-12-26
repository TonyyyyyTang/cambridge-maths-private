import numpy as np, sympy as sp
from scipy.stats import gamma,chi2
g=np.random.default_rng(2)
z=sp.symbols('z',positive=True)
for n in range(1,8):
    W=1-sp.exp(-z)*sum(z**j/sp.factorial(j) for j in range(n))
    assert sp.simplify(sp.diff(W,z)-z**(n-1)*sp.exp(-z)/sp.factorial(n-1))==0
for n,al,l0,l1 in((1,.05,1,2),(4,.1,.7,1.5),(10,.05,2,3)):
    c=chi2.ppf(al,2*n)/(2*l0)
    def W(l):
        t=l*c; s=0.; q=1.
        for j in range(n): s+=q; q*=t/(j+1)
        return 1-np.exp(-t)*s
    assert abs(W(l0)-al)<1e-9
    ls=np.linspace(.01,8,400); w=np.array([W(l) for l in ls])
    assert (np.diff(w)>0).all() and np.allclose(w,gamma.cdf(c*ls,n)) and max(w[ls<=l0])<=al
    N=400000
    X1=g.exponential(1/l1,(N,n)); est=(X1.sum(1)<=c).mean(); assert abs(est-W(l1))<4e-3
    # competing size-alpha tests: small X_1, small min, small max; large sum
    comp=[1-(1-al)**(l1/l0), 1-(1-al)**(l1/l0), (1-(1-al**(1/n))**(l1/l0))**n, gamma.sf(gamma.isf(al,n)/l0*l1,n)]
    print(n,"power",round(W(l1),5),"MC",round(est,5),"competitors",np.round(comp,5)); assert max(comp)<=W(l1)+1e-12
print("PASS")
