import numpy as np
N=4096; th=2*np.pi*np.arange(N)/N; z=np.exp(1j*th)
g=lambda phi,w: np.mean(phi*z/(z-w))       # dz = i z dtheta
W=[0,.3,-.5+.4j,.1-.8j]
for n in range(-6,7):
    for w in W:
        assert abs(g(z**n,w)-(w**n if n>=0 else 0))<1e-10
        assert abs(g(np.conj(z)**n,w)-(w**(-n) if n<=0 else 0))<1e-10
for w in W: assert abs(g(z.real**2,w)-(w*w/4+.5))<1e-10
print("three cases ok")
# coefficients for a merely continuous phi
phi=np.abs(np.sin(th))+1j*np.minimum(th,2*np.pi-th)
a=[np.mean(phi*np.exp(-1j*n*th)) for n in range(400)]
for w in W: assert abs(g(phi,w)-sum(a[n]*w**n for n in range(400)))<1e-9
print("power series coefficients ok")
# continuation: F(z)=1/(z-.5)+1/(z-1.5), holomorphic on 1/2<|z|<3/2; g = 1/(w-1.5) inside
F=1/(z-.5)+1/(z-1.5); r=1.4; zr=r*z; Fr=1/(zr-.5)+1/(zr-1.5)
for w in W: assert abs(g(F,w)-1/(w-1.5))<1e-10
for w in W+[1.2,-1.1j]: assert abs(np.mean(Fr*zr/(zr-w))-1/(w-1.5))<1e-10
print("continuation through |z|=r ok")
