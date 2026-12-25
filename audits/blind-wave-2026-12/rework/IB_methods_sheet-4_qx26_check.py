import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.linalg import eigh
P=lambda x:1+x; q=lambda x:3*np.cos(4*x); w=lambda x:1+x*x      # Dirichlet on [0,1]
def shoot(l): return solve_ivp(lambda x,y:[y[1]/P(x),(q(x)-l*w(x))*y[0]],(0,1),[0,1],rtol=1e-10,atol=1e-12).y[0,-1]
g=np.linspace(1,130,60); s=[shoot(l) for l in g]
ev=[brentq(shoot,g[i],g[i+1],xtol=1e-11) for i in range(59) if s[i]*s[i+1]<0]      # problem (i)
X,W=np.polynomial.legendre.leggauss(200); X=(X+1)/2; W=W/2; N=30; n=np.arange(1,N+1)
S=np.sin(np.pi*np.outer(X,n)); D=np.pi*n*np.cos(np.pi*np.outer(X,n))
K=D.T@((W*P(X))[:,None]*D)+S.T@((W*q(X))[:,None]*S); M=S.T@((W*w(X))[:,None]*S)
lam,V=eigh(K,M)                                                  # stationary values of Q (iii)
print('ODE eigenvalues   ',ev); print('stationary Q      ',lam[:len(ev)]); assert np.allclose(ev,lam[:len(ev)],rtol=1e-6)
Q=lambda c:(c@K@c)/(c@M@c); rng=np.random.default_rng(0); amp=1/n**2
for k in range(3):
    for _ in range(20):
        e=rng.normal(size=N)*amp; h=1e-4; assert abs((Q(V[:,k]+h*e)-Q(V[:,k]-h*e))/(2*h))<1e-4*max(1,lam[k])
assert min(Q(rng.normal(size=N)*amp) for _ in range(5000))>=lam[0]
assert Q(V[:,1]+.05*V[:,0])<lam[1]<Q(V[:,1]+.05*V[:,2]); print('first eigenfunction minimises Q; second is a saddle')
# Robin caveat: y'(0)=0,y'(1)=-y(1), p=w=1,q=0
k=brentq(lambda k:k*np.tan(k)-1,.1,1.5); print('Robin lowest eigenvalue',k*k)
Qv=[]
for d in (.5,.1,.01,.001):
    A=1/(2*d+d*d); num=4*A*A*d**3/3; u=d*X; den=(1-d)+d*np.sum(W*(1-A*u*u)**2)
    assert abs(-2*A*d+(1-A*d*d))<1e-12; Qv.append(num/den)
print('Q of admissible trial functions',Qv); assert Qv[-1]<k*k/100
yy=np.cos(k*X); assert abs(np.sum(W*(k*np.sin(k*X))**2)+np.cos(k)**2-k*k*np.sum(W*yy**2))<1e-10   # boundary term restores it
print('ALL PASS')
