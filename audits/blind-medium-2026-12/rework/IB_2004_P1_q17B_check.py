from sympy import *
import numpy as np
x=symbols('x'); n=symbols('n',positive=True,integer=True)
b=simplify(2*integrate(x*(1-x)*sin(n*pi*x),(x,0,1)))
assert simplify(b-4*(1-(-1)**n)/(n*pi)**3)==0
assert integrate((1-2*x)**2,(x,0,1))==Rational(1,3)
assert simplify(summation(1/(2*n-1)**4,(n,1,oo))-pi**4/96)==0
k=np.arange(1,4001,2)
def ser(X,t): return (8/(k*np.pi)**3*np.sin(np.pi*np.outer(X,k))*np.cos(k*np.pi*t)).sum(1)
# compare with an independent leapfrog solution of the wave equation (exact on the grid at unit CFL)
N=200; X=np.linspace(0,1,N+1); u0=X*(1-X); u1=u0.copy(); u1[1:-1]=.5*(u0[2:]+u0[:-2]); u1[0]=u1[-1]=0
m=1
for target in (60,100,170,330):
    while m<target:
        u2=np.zeros(N+1); u2[1:-1]=u1[2:]+u1[:-2]-u0[1:-1]; u0,u1=u1,u2; m+=1
    err=abs(u1-ser(X,target/N)).max(); print("t",target/N,"max error",err); assert err<1e-6
# energy at a generic time from the series
Z=(np.arange(4000)+.5)/4000; kk=k[:500]; t=.3; A=8/(kk*np.pi)**2
yt=-(A*np.sin(np.pi*np.outer(Z,kk))*np.sin(kk*np.pi*t)).sum(1); yx=(A*np.cos(np.pi*np.outer(Z,kk))*np.cos(kk*np.pi*t)).sum(1)
E=(yt**2+yx**2).mean(); print("energy t=0.3",E); assert abs(E-1/3)<1e-5
print("PASS")
