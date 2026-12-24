import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
# work with M=m/hbar^2; check for two values of M that kappa->M, E->-m/(2hbar^2)
def zsol(z0): return brentq(lambda z:z*np.tan(z)-np.sqrt(z0*z0-z*z),1e-14,min(z0,np.pi/2-1e-12))
for M in (1.,2.5):
    for a in (1,.1,.01,1e-3,1e-4):
        z=zsol(np.sqrt(M*a)); kap=z*np.tan(z)/a; print("M",M,"a",a,"kappa/M",kap/M)
    assert abs(kap/M-1)<1e-3
# independent finite-difference spectrum of -1/2 psi''+V psi (hbar=m=1) on [-X,X]; cell-averaged V
def spec(a,X=15,n=60001):
    x,h=np.linspace(-X,X,n,retstep=True); x=x[1:-1]
    fr=np.clip((np.minimum(x+h/2,a)-np.maximum(x-h/2,-a))/h,0,1)
    d=1/h**2-fr/(2*a); w,v=eigh_tridiagonal(d,-np.ones(n-3)/(2*h*h),select='v',select_range=(-1/(2*a)-1,-1e-9)); return w,v
for a in (2.,.5,.1,.02):   # odd state needs a>pi^2/4=2.47
    w,v=spec(a); z=zsol(np.sqrt(a)); E=-(z*np.tan(z)/a)**2/2
    print("a",a,"FD bound states",w,"formula",E,"even:",np.allclose(v[:,0],v[::-1,0],atol=1e-6)); assert len(w)==1 and abs(w[0]-E)<1e-3
w,v=spec(3.); print("a=3 FD",w); assert len(w)==2      # odd state has appeared
# second EVEN state should appear only for z0>pi, a>pi^2=9.87
for a in (9.,12.):
    w,v=spec(a,X=60); ev=[abs(v[:,i]-v[::-1,i]).max()<1e-6 for i in range(len(w))]; print("a",a,"even count",sum(ev)); assert sum(ev)==(1 if a<np.pi**2 else 2)
