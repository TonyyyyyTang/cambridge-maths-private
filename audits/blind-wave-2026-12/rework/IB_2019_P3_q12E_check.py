import numpy as np
# scalar and vector tests on [1,b]; F(t,x)=M*(sin x1 + t, cos x2) is M-Lipschitz (Euclidean norm)
rng=np.random.default_rng(1); b,M=3.0,2.0
t=np.linspace(1,b,4001); dt=t[1]-t[0]
F=lambda f:M*np.stack([np.sin(f[0])+t,np.cos(f[1])])
def I(g): return np.concatenate([np.zeros((2,1)),np.cumsum((g[:,1:]+g[:,:-1])/2,axis=1)*dt],axis=1)
nc=lambda f,c:np.max(np.linalg.norm(f,axis=0)*t**(-c))
c=2*M*b; bound=M*b/(c+1); assert bound<1
worst=0
for _ in range(400):
    f,g=[sum(rng.normal(size=(2,1))*np.sin(k*t+rng.uniform(0,6)) for k in range(1,6))*10**rng.uniform(-3,1) for _ in 'ab']
    assert b**(-c)*nc(f,0)<=nc(f,c)*(1+1e-12) and nc(f,c)<=nc(f,0)
    worst=max(worst,nc(I(F(f))-I(F(g)),c)/nc(f-g,c))
print("worst contraction ratio",worst,"<= bound",bound); assert worst<=bound
# extremal linear case F(t,x)=Mx, f-g=t^c : exact factor sup M t^{-c}(t^{c+1}-1)/(c+1)
ex=np.max(M*t**(-c)*(t**(c+1)-1)/(c+1)); assert ex<bound; print("extremal linear case",ex)
# in the unweighted norm the map is not a contraction here: F=Mx, f-g=1 gives M(b-1)
assert M*(b-1)>1; print("c=0 factor for F=Mx:",M*(b-1))
# iterate y0+phi and compare with an independent ODE solver
from scipy.integrate import solve_ivp
y0=np.array([[.7],[-1.2]]); f=np.zeros((2,t.size))
for _ in range(80): f=y0+I(F(f))
s=solve_ivp(lambda s,v:[M*(np.sin(v[0])+s),M*np.cos(v[1])],(1,b),y0[:,0],t_eval=t,rtol=1e-11,atol=1e-12).y
print("fixed point vs ODE solver:",abs(f-s).max()); assert abs(f-s).max()<1e-4
