"""Direct quadrature of A and of Biot-Savart for loops, against the derived results."""
import numpy as np
from scipy.optimize import brentq
mu0=1.0
def loop(R,I,zc,n=4000):
    p=2*np.pi*np.arange(n)/n
    r=np.c_[R*np.cos(p),R*np.sin(p),zc+0*p]; dl=np.c_[-R*np.sin(p),R*np.cos(p),0*p]*2*np.pi/n
    return r,I*dl
def B(x,L):
    r,dl=L; d=x-r
    return mu0/(4*np.pi)*(np.cross(dl,d)/np.linalg.norm(d,axis=1)[:,None]**3).sum(0)
def A(x,L):
    r,dl=L; return mu0/(4*np.pi)*(dl/np.linalg.norm(x-r,axis=1)[:,None]).sum(0)
def jac(f,x,h=1e-4):
    return np.array([(f(x+h*e)-f(x-h*e))/(2*h) for e in np.eye(3)])  # J[i,j]=d_i f_j
L=loop(1.3,0.7,0.0)
x=np.array([0.4,-0.3,0.8]); J=jac(lambda y:A(y,L),x)
curl=np.array([J[1,2]-J[2,1],J[2,0]-J[0,2],J[0,1]-J[1,0]])
assert np.allclose(curl,B(x,L),atol=1e-7); assert abs(np.trace(J))<1e-7
print("curl A = Biot-Savart and div A = 0 at an off-axis point: OK")
for z in (-2,-.5,0,.9,3):
    b=B(np.array([0,0,z]),L); assert np.allclose(b,[0,0,mu0*.7*1.3**2/2/(1.3**2+z*z)**1.5],atol=1e-12)
print("on-axis field formula, including both signs of z and the centre: OK")
for D in (.1,1,2.5,7,40):
    R=1.3;L1=loop(R,.7,0);L2=loop(2*R,-1.4,D)
    f=lambda z:(B(np.array([0,0,z]),L1)+B(np.array([0,0,z]),L2))[2]
    zs=np.linspace(0,D,201); v=[f(z) for z in zs]
    roots=[brentq(f,a,b,xtol=1e-13) for a,b,p,q in zip(zs,zs[1:],v,v[1:]) if p*q<0]
    assert len(roots)==1 and abs(roots[0]-D/3)<1e-8, (D,roots); assert abs(f(-D))<1e-12
    print(f"D={D}: only zero in (0,D) is {roots[0]:.10f} = D/3; other axial zero z=-D")
