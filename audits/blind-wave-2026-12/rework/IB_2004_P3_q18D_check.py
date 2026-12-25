import sympy as sp, numpy as np
from scipy import integrate, optimize
x,a,l=sp.symbols('x a lambda',positive=True)
y=sp.log(sp.cos(l*x)/sp.cos(l*a))/l
Y,P=sp.symbols('Y P');I=sp.sqrt(1+P**2)*sp.exp(-l*Y)
sub=lambda e:e.subs({Y:y,P:sp.diff(y,x)})
EL=sp.diff(sub(sp.diff(I,P)),x)-sub(sp.diff(I,Y))
FI=sub(I-P*sp.diff(I,P))
for X in (.1,.4,.83):
  v={x:X,l:1.3,a:.9}
  assert abs(sp.N(EL.subs(v)))<1e-12
  assert abs(sp.N(FI.subs(v))-np.cos(1.3*.9))<1e-12
assert sp.simplify(y.subs(x,a))==0 and sp.simplify(y.subs(x,-a))==0
for L,A in ((1.3,.9),(1,1.5),(.5,1)):
  T=integrate.quad(lambda t:np.sqrt(1+np.tan(L*t)**2)*np.cos(L*A)/np.cos(L*t),-A,A)[0]
  print("T",T,"2 sin(la)/l",2*np.sin(L*A)/L,"straight",2*A);assert abs(T-2*np.sin(L*A)/L)<1e-8
# independent: discretised minimisation of travel time
L,A,M=1.3,.9,60;X=np.linspace(-A,A,M+1);h=X[1]-X[0]
def tm(q):
  q=np.r_[0,q,0];d=np.diff(q);r=np.hypot(h,d)
  with np.errstate(all='ignore'): f=np.where(abs(d)<1e-9,np.exp(-L*q[:-1]),(np.exp(-L*q[:-1])-np.exp(-L*q[1:]))/(L*np.where(d==0,1,d)))
  return (r*f).sum()
r=optimize.minimize(tm,.3*np.cos(np.pi*X[1:-1]/2/A),method='BFGS',options=dict(maxiter=3000,gtol=1e-7))
ex=np.log(np.cos(L*X[1:-1])/np.cos(L*A))/L
print("min time",r.fun,"max path error",abs(r.x-ex).max());assert abs(r.x-ex).max()<5e-3 and abs(r.fun-2*np.sin(L*A)/L)<1e-3
print("ALL PASS")
