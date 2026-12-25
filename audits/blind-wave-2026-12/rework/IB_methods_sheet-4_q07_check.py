"""Test the representation formula on the unit disc and unit ball with image Green's functions,
the normal derivative being taken numerically, for non-trivial harmonic u."""
import numpy as np
def G3(x,y):
    ny=np.linalg.norm(y); ys=y/ny**2
    return (-1/np.linalg.norm(x-y,axis=-1)+1/(ny*np.linalg.norm(x-ys,axis=-1)))/(4*np.pi)
def G2(x,y):
    ny=np.linalg.norm(y); ys=y/ny**2
    return (np.log(np.linalg.norm(x-y,axis=-1))-np.log(ny*np.linalg.norm(x-ys,axis=-1)))/(2*np.pi)
def dn(G,X,y,h=1e-4): return (G(X*(1+h),y)-G(X*(1-h),y))/(2*h)
c,w=np.polynomial.legendre.leggauss(80); ph=np.arange(160)*2*np.pi/160
C,P=np.meshgrid(c,ph,indexing='ij'); S=np.sqrt(1-C**2)
X=np.stack([S*np.cos(P),S*np.sin(P),C],-1); W=np.repeat(w[:,None],160,1)*2*np.pi/160
u=lambda z: np.exp(z[...,0])*np.cos(z[...,1])+z[...,0]*z[...,2]-2*z[...,2]+z[...,2]**2-z[...,1]**2
y=np.array([.3,-.2,.4]); assert abs(G3(X,y)).max()<1e-12
I=(W*u(X)*dn(G3,X,y)).sum(); print("ball",I,u(y)); assert abs(I-u(y))<1e-6
t=np.arange(400)*2*np.pi/400; X=np.stack([np.cos(t),np.sin(t)],-1); y=np.array([.5,-.3])
u=lambda z: np.exp(z[...,0])*np.cos(z[...,1])+z[...,0]*z[...,1]+3
assert abs(G2(X,y)).max()<1e-12
I=(u(X)*dn(G2,X,y)).sum()*2*np.pi/400; print("disc",I,u(y)); assert abs(I-u(y))<1e-6
print("ok")
