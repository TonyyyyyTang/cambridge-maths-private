import sympy as sp, numpy as np
from scipy.integrate import quad
x,y,a=sp.symbols('x y a',real=True); t,k=sp.symbols('t kappa',positive=True)
K=sp.exp(-(x-a*t-y)**2/(4*k*t))/sp.sqrt(4*sp.pi*k*t)
assert sp.simplify(K.diff(t)+a*K.diff(x)-k*K.diff(x,2))==0; print("kernel satisfies PDE")
f=sp.Function('f'); s=f(x-a*t); assert sp.simplify((s.diff(t)+a*s.diff(x)).doit())==0; print("(ii) ok")
u0=lambda z:np.exp(-z*z)*(1+np.sin(2*z))
def u(T,X,A=1.3,k=.4):  # substitution y = X-AT-2 sqrt(kT) z
    return quad(lambda z:np.exp(-z*z)*u0(X-A*T-2*np.sqrt(k*T)*z)/np.sqrt(np.pi),-9,9,epsabs=1e-13)[0]
for T in (1e-2,1e-4,1e-6): print("t",T,"error",abs(u(T,.3)-u0(.3)))
assert abs(u(1e-6,.3)-u0(.3))<1e-5
# independent finite-difference solve on a periodic box
N=1024;Lx=40.;X=np.arange(N)*Lx/N-Lx/2;dx=Lx/N;U=u0(X);T=.5;n=4000;dt=T/n
rhs=lambda U:-1.3*(np.roll(U,-1)-np.roll(U,1))/(2*dx)+.4*(np.roll(U,-1)-2*U+np.roll(U,1))/dx**2
for _ in range(n):
    k1=rhs(U);k2=rhs(U+dt/2*k1);k3=rhs(U+dt/2*k2);k4=rhs(U+dt*k3);U=U+dt/6*(k1+2*k2+2*k3+k4)
err=max(abs(U[i]-u(T,X[i])) for i in range(450,600,10)); print("FD vs formula",err); assert err<3e-3
print("PASS")
