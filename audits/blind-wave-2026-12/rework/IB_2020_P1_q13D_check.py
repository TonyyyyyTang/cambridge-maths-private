import numpy as np
from scipy.optimize import minimize
A,B,al,T=1.,2.5,2.0,1.3; n=80
def unpack(q): return np.r_[A,np.exp(q[:n-1]),B],np.r_[0,q[n-1:],al]
def xy(q): r,t=unpack(q); return r*np.cos(t),r*np.sin(t),r
# chord lengths in the plane; midpoint value of 1/r. Direct minimisation, no Euler-Lagrange used.
def seg(q):
    x,y,r=xy(q); rm=(r[1:]+r[:-1])/2; return np.diff(x)**2+np.diff(y)**2,rm
def P1(q): d,rm=seg(q); return np.sum(np.sqrt(d)/rm)
def P2(q): d,rm=seg(q); return np.sum(d/rm)/(T/n)
s=np.linspace(0,1,n+1)[1:-1]
q0=np.r_[np.log(A+(B-A)*s)+.3*np.sin(np.pi*s),al*s+.2*np.sin(2*np.pi*s)]
o1=minimize(P1,q0,method='L-BFGS-B',options=dict(maxiter=5000,maxfun=10**7,ftol=1e-15,gtol=1e-9))
ex1=np.hypot(np.log(B/A),al); r,t=unpack(o1.x)
print("P1 numeric",o1.fun,"formula",ex1,"max |ln r - spiral|",np.abs(np.log(r/A)-t/al*np.log(B/A)).max())
assert abs(o1.fun-ex1)<1e-3 and np.abs(np.log(r/A)-t/al*np.log(B/A)).max()<1e-2
o2=minimize(P2,q0,method='L-BFGS-B',options=dict(maxiter=5000,maxfun=10**7,ftol=1e-15,gtol=1e-9))
E=4*(A+B-2*np.sqrt(A*B)*np.cos(al/2))/T**2; h=2*np.sqrt(A*B)*np.sin(al/2)/T
r,t=unpack(o2.x); dt=T/n; rm=(r[1:]+r[:-1])/2; rd=np.diff(r)/dt; td=np.diff(t)/dt
print("P2 numeric",o2.fun,"formula E*T",E*T)
print("r*thetadot range",(rm*td).min(),(rm*td).max(),"h",h)
res=rd**2-(E*rm-h*h); print("max |rdot^2-(E r-h^2)|",np.abs(res).max(),"scale",(E*rm).max())
assert abs(o2.fun-E*T)<2e-3*E*T and np.abs(rm*td-h).max()<.02*h and np.abs(res).max()<.02*(E*rm).max()
print("OK")
