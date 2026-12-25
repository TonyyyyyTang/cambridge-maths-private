import numpy as np, sympy as sp
from scipy.integrate import quad
for a in (.5,2.):
    for k in (0,.7,3.): assert abs(2*quad(lambda x:np.exp(-a*x)*np.cos(k*x),0,60/a,limit=400)[0]-2*a/(a*a+k*k))<1e-8
x,w=sp.symbols('x omega',positive=True)
u=(sp.exp(-x)-sp.exp(-w*x)/w)/(w**2-1)       # x>0, |omega|=omega
assert sp.simplify(-sp.diff(u,x,2)+w**2*u-sp.exp(-x))==0 and sp.simplify(sp.diff(u,x).subs(x,0))==0
print("ODE holds for x>0, u'(0+)=0 so even extension is C^1 and solves the equation")
# Green's function check, independent of the transform
for W in (.5,-2.,3.):
    aW=abs(W)
    for X in (0,.8,-2.):
        G=sum(quad(lambda y:np.exp(-aW*abs(X-y)-abs(y))/(2*aW),*p)[0] for p in [(-60,min(X,0)),(min(X,0),max(X,0)),(max(X,0),60)])
        f=(np.exp(-abs(X))-np.exp(-aW*abs(X))/aW)/(W*W-1); assert abs(G-f)<1e-7
print("matches Green's-function convolution, omega = 0.5, -2, 3")
ft=lambda F,k:quad(lambda y:F(y)*np.cos(k*y),-12,12,limit=300)[0]-1j*quad(lambda y:F(y)*np.sin(k*y),-12,12,limit=300)[0]
f=lambda y:np.exp(-(y-.5)**2);g=lambda y:(1+y)*np.exp(-y*y)
K=np.linspace(-14,14,801);fk=np.array([ft(f,k) for k in K]);gk=np.array([ft(g,k) for k in K])
for X,t in [(.3,1.),(-1,2.5)]:
    inv=np.trapz((fk*np.cos(K*t)+gk*t*np.sinc(K*t/np.pi))*np.exp(1j*K*X),K)/2/np.pi
    d=.5*(f(X-t)+f(X+t))+.5*quad(g,X-t,X+t)[0]; print("d'Alembert",inv.real,d); assert abs(inv-d)<1e-8
