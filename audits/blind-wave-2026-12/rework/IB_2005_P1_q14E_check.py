"""Finite-difference Poisson solve on the half disk (phi is odd in theta) against the series and the integral."""
import numpy as np, scipy.sparse as s
from scipy.sparse.linalg import spsolve
from scipy.integrate import quad
for n in (1,2,3,4,5): 
    c=(quad(lambda t:np.sin(n*t),0,np.pi)[0]-quad(lambda t:np.sin(n*t),np.pi,2*np.pi)[0])/np.pi
    assert abs(c-(4/np.pi/n if n%2 else 0))<1e-10
n=np.arange(1,4001,2.)
ser=lambda r,t:4/np.pi*np.sum((r**n-r*r)/(n*(n*n-4))*np.sin(n*t))
S=-4/np.pi*np.sum(1/(n*(n+2))**2); closed=-(np.pi**2-8)/(4*np.pi)
def solve(N,M):
    d=1/N;a=np.pi/M;r=d*np.arange(1,N)
    R=s.diags([(1/d**2-1/(2*r*d))[1:],-2/d**2*np.ones(N-1),(1/d**2+1/(2*r*d))[:-1]],[-1,0,1])
    T=s.diags([1,-2,1],[-1,0,1],shape=(M-1,M-1))/a**2
    P=spsolve((s.kron(R,s.eye(M-1))+s.kron(s.diags(1/r**2),T)).tocsc(),np.ones((N-1)*(M-1))).reshape(N-1,M-1)
    return P,2*np.sum(P*r[:,None])*d*a
P1,I1=solve(100,100);P,I=solve(200,200); ext=(4*I-I1)/3
for i,j in [(100,100),(160,50),(40,150)]: print("phi",i/200,"theta",j,"/200 pi: FD",P[i-1,j-1],"series",ser(i/200,j*np.pi/200)); assert abs(P[i-1,j-1]-ser(i/200,j*np.pi/200))<1e-4
print("integral: FD extrapolated",ext,"stated series",S,"closed form -(pi^2-8)/(4pi)",closed); assert abs(ext-S)<2e-4 and abs(S-closed)<1e-9
