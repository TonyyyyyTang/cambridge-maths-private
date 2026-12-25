import numpy as np, sympy as sp
from scipy.integrate import quad, dblquad
# 1. torus curvature from the fundamental forms, and the two integrals
u,v=sp.symbols('u v',real=True)
s=sp.Matrix([(2+sp.cos(u))*sp.cos(v),(2+sp.cos(u))*sp.sin(v),sp.sin(u)])
su,sv=s.diff(u),s.diff(v); n=su.cross(sv)
E,F,G=su.dot(su),su.dot(sv),sv.dot(sv); W2=sp.simplify(E*G-F**2)
L,M,N=[s.diff(a,b).dot(n) for a,b in((u,u),(u,v),(v,v))]
K=sp.simplify((L*N-M**2)/W2**2)
assert sp.simplify(K-sp.cos(u)/(2+sp.cos(u)))==0
k=sp.lambdify(u,K*(2+sp.cos(u)))
p=2*np.pi*quad(k,-np.pi/2,np.pi/2)[0]; m=2*np.pi*quad(k,np.pi/2,3*np.pi/2)[0]
print('torus: K =',K,' int T+ /pi =',p/np.pi,' int T- /pi =',m/np.pi)
assert abs(p-4*np.pi)<1e-9 and abs(m+4*np.pi)<1e-9
# 2. total curvature of a graph equal to the plane outside the unit disc is 0, but K takes both signs
x,y=sp.symbols('x y',real=True)
f=sp.exp(-1/(1-x**2-y**2))*(3+2*x-y+4*x*y)
fx,fy=f.diff(x),f.diff(y); H=f.diff(x,2)*f.diff(y,2)-f.diff(x,y)**2
g=sp.lambdify((x,y),H/(1+fx**2+fy**2)**sp.Rational(3,2),cse=True)
R,wr=np.polynomial.legendre.leggauss(300); R=(R+1)/2*0.9995; wr=wr/2*0.9995
t=np.arange(400)*2*np.pi/400
RR,TT=np.meshgrid(R,t,indexing='ij'); val=g(RR*np.cos(TT),RR*np.sin(TT))
I=(wr[:,None]*RR*val).sum()*2*np.pi/400; A=(wr[:,None]*RR*abs(val)).sum()*2*np.pi/400
print('graph: int K dA =',I,' int |K| dA =',A,' min,max integrand',val.min(),val.max())
assert abs(I)<1e-6 and A>0.1
print('OK')
