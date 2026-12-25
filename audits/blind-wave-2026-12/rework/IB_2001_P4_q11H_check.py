import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
X,W=leggauss(200)
for a,l in ((1,2.1),(1,2.6),(1,3.1),(2,5.0)):
    F=lambda k:2*np.sinh(k*a)-l*k
    ks=np.linspace(1e-3,20/a,200001); s=np.sign(F(ks)); assert (np.diff(s)!=0).sum()==1
    k=brentq(F,1e-3,20/a); x=a*X; w=a*W
    y=(np.cosh(k*x)-np.cosh(k*a))/k; yp=np.sinh(k*x)
    L=lambda q:np.sum(w*np.sqrt(1+q**2)); A=lambda p,q:2*np.pi*np.sum(w*abs(p)*np.sqrt(1+q**2))
    assert abs(L(yp)-l)<1e-10
    assert abs(A(y,yp)-np.pi/k**2*(np.sinh(2*k*a)-2*k*a))<1e-9
    # variations eta vanishing at +-a; correct with multiple c of zeta to keep length l
    z,zp=a*a-x*x,-2*x
    for eta,etap in (((a*a-x*x)*np.sin(x),-2*x*np.sin(x)+(a*a-x*x)*np.cos(x)),((a*a-x*x)*x**2,2*a*a*x-4*x**3),((a*a-x*x)*np.exp(x),(a*a-x*x-2*x)*np.exp(x))):
        r=[]
        for ep in (1e-2,1e-3):
            d=[]
            for sg in (1,-1):
                c=brentq(lambda c:L(yp+sg*ep*etap+c*zp)-l,-.2,.2,xtol=1e-15)
                d.append(A(y+sg*ep*eta+c*z,yp+sg*ep*etap+c*zp)-A(y,yp))
            r.append(((d[0]-d[1])/(2*ep),d[0]/ep**2))
        # central difference must be O(eps^2): falls by ~100 when eps falls by 10 (or is rounding error)
        assert (abs(r[1][0])<1e-9 or abs(r[1][0])<0.015*abs(r[0][0])) and r[1][1]<0
    print(f"a={a} l={l}: k={k:.6f} unique, length ok, A={A(y,yp):.6f}, dA/deps -> 0 at fixed length, second variation negative")
