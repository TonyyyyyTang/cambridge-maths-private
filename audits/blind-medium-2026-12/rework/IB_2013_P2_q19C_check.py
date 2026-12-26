import numpy as np
from scipy.optimize import brentq
# nonlinear Lipschitz problem f=sin(y)+t (L=1), T=2; reference by RK4
f=lambda t,y:np.sin(y)+t
def rk(N,T=2.):
    h=T/N;y=1.;o=[y]
    for i in range(N):
        t=i*h;a=f(t,y);b=f(t+h/2,y+h*a/2);c=f(t+h/2,y+h*b/2);d=f(t+h,y+h*c);y+=h*(a+2*b+2*c+d)/6;o.append(y)
    return np.array(o)
R=rk(6400);tt=np.linspace(0,2,6401);ypp=np.cos(R)*f(tt,R)+1;c=abs(ypp).max()/2
E=[]
for N in (25,50,100,200,400):
    h=2/N;y=1.;e=0
    for i in range(N):
        t=(i+1)*h;y0=y;y=brentq(lambda z:z-y0-h*f(t,z),y0-10,y0+10,xtol=1e-14);e=max(e,abs(y-R[(i+1)*(6400//N)]))
    b=c*h*((1-h)**(-N)-1);b2=c*h*(np.exp(4)-1);E.append(e);print(N,'error',e,'bounds',b,b2);assert e<=b<=b2
print('orders',np.log2(np.array(E[:-1])/E[1:]));assert abs(np.log2(E[-2]/E[-1])-1)<.03
# y'=2t: error exactly h t_n
h=.1;y=0
for n in range(1,11): y+=h*2*n*h;assert abs(y-(n*h)**2-h*n*h)<1e-12
# stability domain by iteration
rng=np.random.default_rng(0)
for z in rng.uniform(-3,3,500)+1j*rng.uniform(-3,3,500):
    if abs(abs(1-z)-1)<.02: continue
    y=1.
    for _ in range(3000):
        y=y/(1-z)
        if abs(y)>1e6 or abs(y)<1e-9: break
    assert (abs(y)<1e-6)==(abs(1-z)>1)
print('PASS')
