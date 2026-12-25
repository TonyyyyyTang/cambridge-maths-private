import sympy as sp, numpy as np
x=sp.symbols('x',real=True);n=sp.symbols('n',integer=True,positive=True)
for N in (2,3,7,20):
    h=sp.Rational(1,2)
    fl=1-N*(h-x); fr=1-N*(x-h) # 1-f_N on the two sides of 1/2
    I=sp.integrate(1-N*(h-x),(x,h-sp.Rational(1,N),h))+sp.integrate(1-N*(x-h),(x,h,h+sp.Rational(1,N)))
    assert I==sp.Rational(1,N)
    X=np.linspace(0,1,200001);f=np.minimum(1,N*abs(X-.5));w=1-f
    assert f[100000]==0 and abs(((w[1:]+w[:-1])/2).sum()*(X[1]-X[0])-1/N)<1e-6
assert sp.simplify(sp.integrate(x**n,(x,0,1))-1/(n+1))==0
# finite-dimensional equivalence: norm N(v)=|v1-v2|+max|vi| bounded above/below on the unit circle
th=np.linspace(0,2*np.pi,100001);v=np.array([np.cos(th),np.sin(th)])
Nv=abs(v[0]-v[1])+abs(v).max(0);C=np.hypot(1+1,1+1)
print("min,max on sphere",Nv.min(),Nv.max(),"bound (sum N(e_i)^2)^.5 =",C);assert 0<Nv.min() and Nv.max()<=C
print("||1-f_n||_1=1/n, ||x^n||_1=1/(n+1), ||x^n||_inf=1: OK")
