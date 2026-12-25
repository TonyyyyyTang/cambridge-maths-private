import numpy as np, itertools
from scipy.stats import special_ortho_group
a=1.7; d=np.eye(3)
g=lambda A,B,C:A*np.einsum('ij,kl->ijkl',d,d)+B*np.einsum('ik,jl->ijkl',d,d)+C*np.einsum('il,jk->ijkl',d,d)
R=special_ortho_group.rvs(3,random_state=3); T=g(.3,-1.1,2.2)
assert np.allclose(np.einsum('ia,jb,kc,ld,abcd->ijkl',R,R,R,R,T),T)
# direct quadrature; Hessian of 1/r by finite differences, not by the formula
c,wc=np.polynomial.legendre.leggauss(12); ph=2*np.pi*np.arange(24)/24
r,wr=np.polynomial.legendre.leggauss(8); r=a*(r+1)/2; wr=wr*a/2
f=lambda x:1/np.sqrt((x**2).sum(-1))
C,PH,RR=np.meshgrid(c,ph,r,indexing='ij'); W=(wc[:,None,None]*(2*np.pi/24)*wr[None,None,:]*RR**2)
s=np.sqrt(1-C**2); x=np.stack([RR*s*np.cos(PH),RR*s*np.sin(PH),RR*C],-1)
H=np.zeros(RR.shape+(3,3)); e=1e-3*RR[...,None]
for k in range(3):
    for l in range(3):
        H[...,k,l]=(f(x+e*d[k]+e*d[l])-f(x+e*d[k]-e*d[l])-f(x-e*d[k]+e*d[l])+f(x-e*d[k]-e*d[l]))/(4*e[...,0]**2)
B=np.einsum('abc,abci,abcj,abckl->ijkl',W,x,x,H)
E=g(-4*np.pi*a*a/15,2*np.pi*a*a/5,2*np.pi*a*a/5)
print('B1111/a^2',B[0,0,0,0]/a**2,'expect',8*np.pi/15); print('B1122/a^2',B[0,0,1,1]/a**2,'expect',-4*np.pi/15); print('B1212/a^2',B[0,1,0,1]/a**2,'expect',2*np.pi/5)
print('max error, all 81 components',abs(B-E).max()); assert abs(B-E).max()<1e-4; print('PASS')
