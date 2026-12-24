"""Units hbar=m=a=1. Transcendental roots vs an independent matrix diagonalisation; limit of eta_n."""
import numpy as np
from scipy.optimize import brentq
def eta(n,k):   # y=(n+1/2)pi+d, tan y=-y/k  <=>  tan d = k/y
    y0=(n+.5)*np.pi
    d=brentq(lambda d:np.sin(d)*(y0+d)-k*np.cos(d),0,np.pi/2,xtol=1e-15)
    y=y0+d; assert abs(np.sin(y)*k+y*np.cos(y))<1e-8*(1+y)
    return d*(2*y0+d)/2
for k in (0.5,3.,40.):
    # even sector in basis cos((j+1/2)pi x): H = diag(E_j) + k * (all ones)
    lam=[]
    for N in (1000,2000):
        j=np.arange(N); lam.append(np.linalg.eigvalsh(np.diag(((j+.5)*np.pi)**2/2)+k*np.ones((N,N)))[:5])
    ex=2*lam[1]-lam[0]            # truncation error is O(1/N)
    pred=np.array([((n+.5)*np.pi)**2/2+eta(n,k) for n in range(5)])
    assert np.allclose(ex,pred,rtol=1e-4),(ex,pred)
    es=[eta(n,k) for n in (0,1,2,10,100,1000,10000)]
    assert all(0<e<k for e in es)
    print(f"kappa={k}: matrix E={ex.round(4)}, roots E={pred.round(4)}")
    print("   eta_n (n=0,1,2,10,100,1000,10000):",np.round(es,6)," kappa/a =",k)
    assert abs(es[-1]-k)<1e-4*k
    n=10000; print("   eta_n/E_n at n=10000:",es[-1]/(((n+.5)*np.pi)**2/2))
