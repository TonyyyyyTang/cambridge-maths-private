import numpy as np
from scipy.integrate import quad
a,L,c=1.3,2.0,0.7
Hv=lambda t:1.*(t>=0)
def y(x,t,N=60): return a*sum(Hv(t-(2*n*L+x)/c)-Hv(t-(2*(n+1)*L-x)/c) for n in range(N))
# (b) f'' transform, f=exp(-t)cos2t+t
f2=lambda t:np.exp(-t)*(-3*np.cos(2*t)+4*np.sin(2*t))
p=1.4; F=quad(lambda t:(np.exp(-t)*np.cos(2*t)+t)*np.exp(-p*t),0,60,limit=300)[0]
assert abs(quad(lambda t:f2(t)*np.exp(-p*t),0,60,limit=300)[0]-(p*p*F-p*1-(-1+1)))<1e-8
# (c)(i),(ii) integrate the piecewise constant series exactly between its jumps, compare with Y
for x in (.3,1.,1.7):
    for p in (.4,1.1):
        j=sorted([0]+[(2*n*L+x)/c for n in range(40)]+[(2*(n+1)*L-x)/c for n in range(40)])
        num=sum(y(x,(u+v)/2)*(np.exp(-p*u)-np.exp(-p*v))/p for u,v in zip(j,j[1:]))
        Y=a*np.sinh(p*(L-x)/c)/(p*np.sinh(p*L/c)); assert abs(num-Y)<1e-9
# direct PDE simulation: leapfrog with Courant number 1
M=200; dx=L/M; dt=dx/c; u0=np.zeros(M+1); u0[0]=a; u1=u0.copy(); u1[1]=0
err=0;mid=[]
xs=np.linspace(0,L,M+1)
# first step from rest: interior u1=(u0[i+1]+u0[i-1])/2 for smooth data; front itself handled by excluding jump cells
u1[1:-1]=.5*(u0[2:]+u0[:-2])
for k in range(1,1601):
    t=k*dt; ex=np.array([y(x,t) for x in xs[1:-1]]) if k%97==0 else None
    if ex is not None:
        ex2=np.array([.5*(y(x,t-2.6*dt)+y(x,t+2.6*dt)) for x in xs[1:-1]]); ok=abs(ex-ex2)<1e-12
        ok&=np.array([abs(y(x-2.6*dx,t)-y(x+2.6*dx,t))<1e-12 if 3*dx<x<L-3*dx else False for x in xs[1:-1]])
        err=max(err,abs(u1[1:-1]-ex)[ok].max())
    u2=u1.copy(); u2[1:-1]=u1[2:]+u1[:-2]-u0[1:-1]; u0,u1=u1,u2
print("PDE simulation max error off the fronts",err); assert err<1e-9
# Fourier solution
n=np.arange(1,200001)
for x,t in ((.5,1.),(1.,2.),(1.,5.),(1.6,9.3)):
    fo=a*(1-x/L)-np.sum(2*a/(n*np.pi)*np.sin(n*np.pi*x/L)*np.cos(n*np.pi*c*t/L)); assert abs(fo-y(x,t))<1e-3
print("midpoint/a at t=(0.25,1,2,3,4,5)L/c:",[float(y(L/2,s*L/c)/a) for s in (.25,1,2,3,4,5)])
print("PASS")
