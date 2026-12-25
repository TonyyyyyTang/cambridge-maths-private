import numpy as np
# F(t,x)=sin(3t+2x)+x/2, a=1, x0=0.3, r=1: K<=2.5; compute C on a grid
F=lambda t,x:np.sin(3*t+2*x)+x/2
a,x0,r,K=1,.3,1,2.5
T,Xg=np.meshgrid(np.linspace(-a,a,801),np.linspace(x0-r,x0+r,801)); C=abs(F(T,Xg)).max()*1.0001
b=.99*min(a,r/C,1/K); t=np.linspace(-b,b,4001); h=t[1]-t[0]; m=2000
def Tm(x):
    f=F(t,x); I=np.concatenate([[0],np.cumsum((f[1:]+f[:-1])*h/2)]); return x0+I-I[m]
rng=np.random.default_rng(0); worst=0
def rnd(): return x0+r*np.sin(sum(rng.normal()*np.sin((j+1)*t+rng.normal()*3) for j in range(4)))
for _ in range(300):
    x,y=rnd(),rnd(); assert abs(Tm(x)-x0).max()<=r+1e-9
    worst=max(worst,abs(Tm(x)-Tm(y)).max()/abs(x-y).max())
print('Kb',K*b,'worst observed contraction ratio',worst); assert worst<=K*b
L=[]
for s in range(4):
    x=rnd()
    for _ in range(80): x=Tm(x)
    L.append(x)
assert max(abs(z-L[0]).max() for z in L)<1e-12
d=np.gradient(L[0],h); assert abs(d-F(t,L[0]))[1:-1].max()<1e-5 and abs(L[0][m]-x0)<1e-14
print('Picard iterates from 4 random starts share one limit, which solves the ODE on [-b,b], b =',b); print('ALL PASS')
