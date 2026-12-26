"""Series versus direct projections and an independent finite-difference solution."""
import numpy as np, sympy as sp
x=sp.symbols('x',real=True)
for n in range(0,8):
    c=(1 if n==0 else 2)/sp.pi*sp.integrate(x*sp.cos(n*x),(x,0,sp.pi))
    want=sp.pi/2 if n==0 else (-4/(sp.pi*n**2) if n%2 else 0)
    assert sp.simplify(c-want)==0
print("Fourier coefficients n=0..7: OK")
b,c=1.3,0.7
def series(X,t,N=20000):
    k=2*np.arange(1,N+1)-1
    return np.array([b*np.pi/2-4*b/np.pi*np.sum(np.cos(k*z)*np.cos(k*c*t)/k**2) for z in X])
def P(z):
    z=(np.asarray(z)+np.pi)%(2*np.pi)-np.pi
    return b*np.abs(z)
X=np.linspace(0,np.pi,41); err=0
for t in (0,.3,1.,2.7,5.,9.):
    err=max(err,np.max(abs(series(X,t)-.5*(P(X+c*t)+P(X-c*t)))))
print("series vs d'Alembert, max error",err); assert err<1e-4
# leapfrog with reflecting (Neumann) ends, starting only from the initial data
M=1600; h=np.pi/M; r=0.9; dt=r*h/c; g=np.linspace(0,np.pi,M+1)
def lap(y):
    L=np.empty_like(y); L[1:-1]=y[2:]-2*y[1:-1]+y[:-2]; L[0]=2*(y[1]-y[0]); L[-1]=2*(y[-2]-y[-1]); return L
y0=b*g; y1=y0+.5*r*r*lap(y0); n=1
while n*dt<5: y0,y1=y1,2*y1-y0+r*r*lap(y1); n+=1
e=np.max(abs(y1-.5*(P(g+c*n*dt)+P(g-c*n*dt))))
print("finite difference vs d'Alembert at t=%.3f, max error %.2e"%(n*dt,e)); assert e<2e-2
