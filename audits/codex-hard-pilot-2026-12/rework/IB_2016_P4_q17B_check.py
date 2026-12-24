import numpy as np, sympy as sp
from scipy.integrate import quad
pi=np.pi
def G(x,y,a,b):
    L=lambda u,v: np.log(np.hypot(x-u,y-v))/(2*pi)
    return L(a,b)-L(-a,b)-L(a,-b)+L(-a,-b)
# G vanishes on both axes; outward normal derivative by finite differences = claimed kernel
def K(t,a,b): return 4*a*b*t/(pi*((t-a)**2+b*b)*((t+a)**2+b*b))
h=1e-5
for a,b in [(.7,1.3),(2.,.4)]:
    for t in (.3,1.1,2.5):
        assert abs(G(t,0,a,b))<1e-14 and abs(G(0,t,a,b))<1e-14
        assert abs(-(G(t,h,a,b)-G(t,-h,a,b))/(2*h)-K(t,a,b))<1e-7
        assert abs(-(G(h,t,a,b)-G(-h,t,a,b))/(2*h)-K(t,b,a))<1e-7
        # quarter-disc function vanishes on the arc |r|=R
        R=9.; s=R*R/(a*a+b*b); th=t/2
        p=(R*np.cos(th),R*np.sin(th)); assert abs(G(*p,a,b)-G(*p,s*a,s*b))<1e-13
def F(a,b): return sum(quad(lambda t:np.exp(-t*t)*K(t,a,b),lo,hi,points=pts,epsabs=1e-13,epsrel=1e-12,limit=400)[0]
    for lo,hi,pts in [(0,a+8,[a] )])
phi=lambda a,b:F(a,b)+F(b,a)
# the kernel has total mass 1 (psi=1)
a,b=.7,1.3
m=quad(lambda t:K(t,a,b)+K(t,b,a),0,np.inf)[0]; print("mass",m); assert abs(m-1)<1e-8
# harmonic
h=.02
for a,b in [(.7,1.3),(1.5,.6)]:
    # 4th-order Laplacian
    d2=lambda f:(-f(2*h)+16*f(h)-30*f(0)+16*f(-h)-f(-2*h))/(12*h*h)
    lap=d2(lambda e:phi(a+e,b))+d2(lambda e:phi(a,b+e)); print("laplacian",lap); assert abs(lap)<1e-5
for x in (.3,1.,2.):
    print("bc",x,phi(x,1e-3),np.exp(-x*x)); assert abs(phi(x,1e-3)-np.exp(-x*x))<3e-3
    assert abs(phi(1e-3,x)-np.exp(-x*x))<3e-3
print("corner",phi(1e-3,2e-3)); assert abs(phi(1e-3,2e-3)-1)<1e-2
print("far",phi(30,30),phi(60,1)); assert phi(30,30)<1e-2 and phi(60,1)<1e-2
print("all checks passed")
