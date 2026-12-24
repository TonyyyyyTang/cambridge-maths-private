import numpy as np, sympy as sp
from scipy.integrate import quad
for n in range(1,6):
    a=2*(quad(lambda x:x*np.sin(n*np.pi*x),0,.5)[0]+quad(lambda x:(1-x)*np.sin(n*np.pi*x),.5,1)[0])
    assert abs(a-4*np.sin(n*np.pi/2)/(n*np.pi)**2)<1e-10
print("a_n ok")
t,w=sp.symbols('t omega',positive=True); K=w**2+sp.Rational(1,4)
T=sp.exp(-t/2)*(sp.cos(w*t)+sp.sin(w*t)/(2*w))
assert sp.simplify(T.diff(t,2)+T.diff(t)+K*T)==0 and T.subs(t,0)==1 and sp.simplify(T.diff(t).subs(t,0))==0
G=1+sp.sin(2*w*t)/(2*w)+(1-sp.cos(2*w*t))/(4*w**2)
assert sp.simplify(sp.expand_trig(T.diff(t)**2+K*T**2-K*sp.exp(-t)*G))==0
assert sp.simplify(sp.expand_trig(sp.diff(K*sp.exp(-t)*G/2,t)+T.diff(t)**2))==0
print("mode ODE, energy identity and dE/dt=-T'^2 ok")
# independent finite-difference solution of the PDE with a smooth multi-mode datum
a={1:1.,2:-.4,3:.3}; N=800; x=np.linspace(0,1,N+1); h=x[1]; dt=h/2
f=sum(c*np.sin(n*np.pi*x) for n,c in a.items())
lap=lambda u:np.r_[0,(u[2:]-2*u[1:-1]+u[:-2])/h**2,0]
u0=f.copy(); u1=f+dt**2/2*lap(f); s=dt
def En(tt):
    e=0
    for n,c in a.items():
        W=np.sqrt((n*np.pi)**2-.25); e+=c*c*(n*np.pi)**2/4*np.exp(-tt)*(1+np.sin(2*W*tt)/(2*W)+(1-np.cos(2*W*tt))/(4*W*W))
    return e
Es=[];step=1
while s<2-1e-9:
    u2=(2*u1-(1-dt/2)*u0+dt**2*lap(u1))/(1+dt/2)
    if step%400==0:
        yt=(u2-u0)/(2*dt); yx=np.gradient(u1,h,edge_order=2)
        e=.5*np.trapz(yt**2+yx**2,x); y=sum(c*np.exp(-s/2)*(np.cos(W*s)+np.sin(W*s)/(2*W))*np.sin(n*np.pi*x) for n,c in a.items() for W in [np.sqrt((n*np.pi)**2-.25)])
        print("t=%.3f E_fd=%.6f E_formula=%.6f max|y err|=%.1e"%(s,e,En(s),abs(y-u1).max())); assert abs(e-En(s))<1e-3 and abs(y-u1).max()<1e-3; Es.append(e)
    u0,u1=u1,u2; s+=dt; step+=1
assert all(np.diff(Es)<0)
assert all(np.diff([En(v) for v in np.linspace(0,5,5000)])<0); print("decreasing ok")
