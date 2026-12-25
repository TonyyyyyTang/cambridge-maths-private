import numpy as np
from scipy.special import jv,jvp,jn_zeros
from scipy.integrate import quad
# norm integral, orthogonality, sign-independence for negative n
for n in range(-3,4):
    z=jn_zeros(abs(n),3)
    for a in z:
        for b in z:
            I=quad(lambda r:jv(n,a*r)*jv(n,b*r)*r,0,1)[0]
            e=(a==b)*jvp(n,a)**2/2
            assert abs(I-e)<1e-9
        assert abs(jvp(n,a)**2-jv(n+1,a)**2)<1e-12
# general coefficient formula: rebuild a generic initial field from c_nk
f=lambda r,t:(1-r*r)*(1+r*np.cos(t)+2*r**2*np.sin(2*t))
gr,wr=np.polynomial.legendre.leggauss(80); gr=(gr+1)/2; wr=wr/2
th=np.arange(32)*2*np.pi/32
R,T=np.meshgrid(gr,th,indexing='ij'); F=f(R,T)
p=(0.37,1.1); s=0
for n in range(-4,5):
    for j in jn_zeros(abs(n),25):
        c=(F*jv(n,j*R)*np.exp(-1j*n*T)*(wr*gr)[:,None]).sum()*2*np.pi/32/(np.pi*jvp(n,j)**2)
        s+=c*jv(n,j*p[0])*np.exp(1j*n*p[1])
print("reconstruction",s,f(*p)); assert abs(s-f(*p))<1e-3
# constant data versus an independent finite-volume solution of the diffusion equation
z=jn_zeros(0,60); c=2/(z*jv(1,z))
for k in range(4):
    assert abs(quad(lambda r:jv(0,z[k]*r)*r,0,1)[0]*2/jv(1,z[k])**2-c[k])<1e-9
from scipy.linalg import expm
N=400;h=1/N;r=(np.arange(N)+.5)*h;A=np.zeros((N,N))
for i in range(N):
    if i>0: w=i*h/(r[i]*h*h);A[i,i-1]+=w;A[i,i]-=w
    if i<N-1: w=(i+1)*h/(r[i]*h*h);A[i,i+1]+=w;A[i,i]-=w
    else: A[i,i]-=2*1/(r[i]*h*h)
for t in (.05,.3):
    u=expm(A*t)@np.ones(N); s=(c[:,None]*jv(0,np.outer(z,r))*np.exp(-z**2*t)[:,None]).sum(0)
    print("t",t,"max diff",abs(u-s).max()); assert abs(u-s).max()<2e-4
lead=c[0]*jv(0,z[0]*r)*np.exp(-z[0]**2*.3)
print("one-term rel. error at t=0.3",abs(u/lead-1).max(),"j01",z[0],"c01",c[0])
print("smallest zeros n=0..3",[jn_zeros(n,1)[0] for n in range(4)])
print("OK")
