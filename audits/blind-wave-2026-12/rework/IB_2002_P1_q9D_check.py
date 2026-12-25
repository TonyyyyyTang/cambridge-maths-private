# units hbar^2/2m=1, a=1: -chi''+V chi = k^2 chi. Compare FD ground state with the root of tan k=-k/sqrt(V0-k^2).
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
def fd(V0,h,X=30.):
    x=np.arange(1,int(round(X/h)))*h; V=np.where(x>1+h/4,V0,0.); V[abs(x-1)<h/4]=V0/2
    w,v=eigh_tridiagonal(2/h**2+V,-np.ones(len(x)-1)/h**2,select='i',select_range=(0,1)); return x,w,v[:,0]
for V0 in (4.,10.,50.,400.):
    K=np.sqrt(V0); hi=min(K,np.pi)
    k=brentq(lambda k:k*np.cos(k)+np.sqrt(max(V0-k*k,0))*np.sin(k),np.pi/2,hi-1e-12)
    assert abs(np.tan(k)+k/np.sqrt(V0-k*k))<1e-8
    w1=fd(V0,.004)[1]; x,w2,v=fd(V0,.002); w=w2+(w2-w1)/3
    v*=np.sign(v.sum()); xm=x[v.argmax()]
    print(f"V0={V0}: k^2={k*k:.7f} FD={w[0]:.7f} ka={k:.4f} max at {xm:.3f} vs pi/2k={np.pi/2/k:.3f} nodeless={(v>-1e-9).all()}")
    assert abs(w[0]-k*k)<1e-4*k*k and abs(xm-np.pi/2/k)<.005 and np.pi/2<k<np.pi and (v>-1e-9).all()
for V0 in (1.,2.,2.4): # K a < pi/2: no bound state: lowest box level stays above V0
    w=fd(V0,.004,30.)[1]; print("V0",V0,"lowest box level",w[0],"> V0"); assert w[0]>V0
print("PASS")
