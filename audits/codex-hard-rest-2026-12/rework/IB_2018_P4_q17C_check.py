import numpy as np
from scipy.integrate import dblquad
# (1) representation formula on the unit disc, u = exp(x) y + x^2 (not harmonic), polar coordinates about x
u=lambda x,y:np.exp(x)*y+x*x
rho=lambda x,y:-(np.exp(x)*y+2)
ux=lambda x,y:np.exp(x)*y+2*x; uy=lambda x,y:np.exp(x)
X,Y=.3,-.4
def smax(t):
    b=X*np.cos(t)+Y*np.sin(t); return -b+np.sqrt(b*b+1-X*X-Y*Y)
vol=dblquad(lambda s,t:np.log(s)/(2*np.pi)*rho(X+s*np.cos(t),Y+s*np.sin(t))*s,0,2*np.pi,0,smax,epsabs=1e-9)[0]
t=2*np.pi*np.arange(4000)/4000; cx,cy=np.cos(t),np.sin(t); d2=(cx-X)**2+(cy-Y)**2
G=np.log(d2)/(4*np.pi); Gn=((cx-X)*cx+(cy-Y)*cy)/(2*np.pi*d2); un=ux(cx,cy)*cx+uy(cx,cy)*cy
val=-vol+np.mean(u(cx,cy)*Gn-G*un)*2*np.pi
print("representation:",val,u(X,Y)); assert abs(val-u(X,Y))<1e-6
# (2) image Green function: zero on the circle, normal derivative = Poisson kernel
def g(x,x0):
    y0=x0/np.dot(x0,x0); return np.log(np.linalg.norm(x-x0)/(np.linalg.norm(x0)*np.linalg.norm(x-y0)))/(2*np.pi)
rng=np.random.default_rng(0); P=lambda r,c:(1-r*r)/(1+r*r-2*r*np.cos(c))/(2*np.pi)
for _ in range(100):
    r,th,al=rng.uniform(.05,.9),*rng.uniform(0,6.28,2); x=r*np.array([np.cos(th),np.sin(th)]); e=np.array([np.cos(al),np.sin(al)])
    assert abs(g(x,e))<1e-12
    h=1e-5; assert abs((g(x,(1+h)*e)-g(x,(1-h)*e))/(2*h)-P(r,th-al))<1e-5*max(1,P(r,th-al)**3*100)
# (3) kernel tends weakly to delta(theta-alpha), harmonic modes a_n r^|n|
al=1.1
for r in (.9,.99,.999):
    N=400000; q=2*np.pi*np.arange(N)/N; w=P(r,q-al)*2*np.pi/N; print(r,w.sum(),(w*np.exp(np.sin(q))).sum(),np.exp(np.sin(al)))
    assert abs(w.sum()-1)<1e-9
    for n in range(5): assert abs((w*np.exp(-1j*n*q)).sum()-r**n*np.exp(-1j*n*al))<1e-9
print("all pass")
