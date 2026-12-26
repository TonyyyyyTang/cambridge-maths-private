# units hbar=2m=1 => k^2=E, l^2=U0-E ; compares claims with a direct finite-difference eigenproblem
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.integrate import quad
a=1.3
def fd(U0,N):
    h=a/N; x=h*np.arange(1,N)
    U=np.where(x<a/2-1e-9,0.,U0); U[np.abs(x-a/2)<1e-9]=U0/2
    w,v=eigh_tridiagonal(2/h**2+U,-np.ones(N-2)/h**2,select='v',select_range=(-1e3,U0))
    p0=np.sqrt(2/a)*np.sin(np.pi*x/a)
    return w,(v.T@p0*np.sqrt(h))**2
for U0 in (30.,200.,900.):
    # roots of k cos(ka/2) sinh(la/2)+ l sin(ka/2) cosh(la/2)=0 scaled (no poles)
    g=lambda E:(np.sqrt(E)*np.cos(np.sqrt(E)*a/2)*np.tanh(np.sqrt(U0-E)*a/2)+np.sqrt(U0-E)*np.sin(np.sqrt(E)*a/2))
    Es=np.linspace(1e-6,U0*(1-1e-9),20001); G=g(Es)
    roots=[brentq(g,Es[i],Es[i+1],xtol=1e-13) for i in range(20000) if G[i]*G[i+1]<0]
    w,p=fd(U0,4000)
    assert w.min()>0 and len(w)==len(roots),(w,roots)
    for E,wf,pf in zip(roots,w,p):
        k,l=np.sqrt(E),np.sqrt(U0-E); s,S=np.sin(k*a/2),np.sinh(l*a/2)
        assert abs(np.tan(k*a/2)/k+np.tanh(l*a/2)/l)<1e-7
        L=lambda x:np.sin(k*x)/s; R=lambda x:np.sinh(l*(a-x))/S; q=lambda x:np.sin(np.pi*x/a)
        num=quad(lambda x:L(x)*q(x),0,a/2)[0]+quad(lambda x:R(x)*q(x),a/2,a)[0]
        den=quad(lambda x:L(x)**2,0,a/2)[0]+quad(lambda x:R(x)**2,a/2,a)[0]
        P=2/a*num**2/den
        pi=np.pi/a
        numc=k/np.tan(k*a/2)*(k*k+l*l)/((pi**2-k*k)*(pi**2+l*l))
        denc=a/4*(1/s**2-1/S**2)-1/(2*k*np.tan(k*a/2))+1/(2*l*np.tanh(l*a/2))
        assert abs(P-2/a*numc**2/denc)<1e-9
        assert abs(E-wf)<1e-3*E and abs(P-pf)<1e-4,(E,wf,P,pf)
        print(f"U0={U0:g} E={E:.5f} FD={wf:.5f} prob={P:.7f} FD={pf:.7f}")
print("PASS")
