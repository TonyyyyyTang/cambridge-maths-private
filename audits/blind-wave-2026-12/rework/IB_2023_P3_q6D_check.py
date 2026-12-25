import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp
# units hbar^2/2m=1. Square well U=0 (|x|<a), U0 outside: always an even state 0<E<U0
a=1.0
for U0 in (0.05,1.,10.):
    top=min(np.sqrt(U0),np.pi/2-1e-12)
    k=brentq(lambda k:k*np.sin(k*a)-np.sqrt(max(U0-k*k,0))*np.cos(k*a),1e-9,top); assert 0<k*k<U0; print('well U0=',U0,'E=',k*k)
# smooth well U=U0-6 sech^2 x, U0=5: levels exactly U0-4,U0-1 (nondegenerate)
h=0.01; x=np.arange(-20,20+h/2,h); U=5-6/np.cosh(x)**2
ev=eigh_tridiagonal(2/h**2+U,-np.ones(len(x)-1)/h**2,select='v',select_range=(-9,5),eigvals_only=True)
print('levels below U0=5:',ev); assert len(ev)==2 and np.allclose(ev,[1,4],atol=1e-3)
# E>U0: every solution keeps chi'^2+k^2chi^2 above the claimed positive bound
rng=np.random.default_rng(0); worst=9
for E in (5.2,6,9,30):
    k=np.sqrt(E-5)
    for _ in range(4):
        y0=rng.normal(size=2); s=solve_ivp(lambda t,y:[y[1],(-6/np.cosh(t)**2-k*k)*y[0]],(0,40),y0,rtol=1e-9,atol=1e-11,max_step=.05)
        W=s.y[1]**2+k*k*s.y[0]**2; V=np.array([6*np.tanh(t) for t in s.t]); bound=W[0]*np.exp(-V/k)
        assert (W>=bound*(1-1e-6)).all(); worst=min(worst,W[s.t>20].min()/W[0]); assert np.ptp(s.y[0][s.t>20])>0
print('smallest W(x>20)/W(0) for E>U0:',worst,' (stays >0)')
print('PASS')
