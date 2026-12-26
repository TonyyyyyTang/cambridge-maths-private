"""Finite-difference Hamiltonian (units hbar^2/2M=1) with grid deltas, compared with the claimed energies."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
def levels(D, centres, L=14.0, h=0.004, k=3):
    N=int(round(L/h)); x=h*np.arange(-N+1,N)
    d=np.full(x.size,2/h**2); e=np.full(x.size-1,-1/h**2)
    for c in centres: d[np.argmin(abs(x-c))]-=1/(D*h)
    w,v=eigh_tridiagonal(d,e,select='i',select_range=(0,k-1)); return x,w,v
for D in (0.4,0.7):
    x,w,v=levels(D,[0.0]); print("single",D,w[:2],"claim",-1/(4*D*D))
    assert abs(w[0]+1/(4*D*D))<2e-4 and w[1]>0
    i=np.argmax(abs(v[:,0])); h=x[1]-x[0]; c=v[:,0]
    jump=(-1.5*c[i]+2*c[i+1]-.5*c[i+2])/h-(1.5*c[i]-2*c[i-1]+.5*c[i-2])/h
    assert abs(jump/c[i]+1/D)<1e-3
a=1.0
for D in (0.3,0.6,0.8,1.3):
    x,w,v=levels(D,[-a,a]); odd=v[:,1]; assert np.allclose(odd,-odd[::-1],atol=1e-5)
    if D<a:
        lam=brentq(lambda l:np.sinh(l*a)*(1-l*D)-l*D*np.cosh(l*a),1e-3,1/D)
        assert abs(np.tanh(lam*a)-lam*D/(1-lam*D))<1e-9
        print("double odd",D,w[1],"claim",-lam**2); assert abs(w[1]+lam**2)<5e-4
    else: print("double odd",D,w[1],"no bound state claimed"); assert w[1]>0
print("PASS")
