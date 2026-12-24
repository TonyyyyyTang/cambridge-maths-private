import numpy as np, sympy as sp, mpmath as mp
h,y,th=sp.symbols('h y theta');f=sp.Function('f')
F,F1,F2=sp.symbols('F F1 F2')
# local expansion: fixed-point iterate k2=f(y+h((1-th)k1+th k2)) to O(h^3) using Taylor of f
k=F
for _ in range(3):
    d=h*((1-th)*F+th*k); k=sp.series(sp.expand(F+F1*d+F2*d**2/2),h,0,3).removeO()
num=sp.expand(h*(F+k)/2); ex=h*F+h**2/2*F1*F+h**3/6*(F1**2*F+F2*F**2)
le=sp.expand(ex-num)
assert le.coeff(h,1)==0 and sp.simplify(le.coeff(h,2))==0
assert sp.simplify(le.coeff(h,3)-((sp.Rational(1,6)-th/2)*F1**2*F-F2*F**2/12))==0
# observed global order with the actual stages (implicit equation solved by root finding)
mp.mp.dps=30
def step(f,y,h,t):
    k1=f(y);k2=mp.findroot(lambda k:k-f(y+h*((1-t)*k1+t*k)),k1); return y+h*(k1+k2)/2
tests=[(lambda y:-y*y,1,lambda T:1/(1+mp.mpf(T))),(lambda y:mp.sin(y),1,lambda T:2*mp.atan(mp.tan(mp.mpf(1)/2)*mp.e**T))]
for t in (mp.mpf(1)/2,mp.mpf(3)/4):
    for f_,y0,sol in tests:
        E=[]
        for N in (40,80,160):
            Y=mp.mpf(y0)
            for _ in range(N): Y=step(f_,Y,mp.mpf(1)/N,t)
            E.append(abs(Y-sol(1)))
        p=[float(mp.log(E[i]/E[i+1],2)) for i in (0,1)];print("theta",t,"orders",p); assert abs(p[1]-2)<.05
# stability: iterate the real stages on y'=lambda y
def R(z,t): k1=z;k2=z*(1+(1-t)*k1)/(1-t*z);return 1+(k1+k2)/2
rng=np.random.default_rng(2);Z=rng.uniform(-12,6,(20000,2));Z=Z[:,0]+1j*rng.uniform(-10,10,20000)
assert np.allclose(R(Z,.5),(1+Z/2)/(1-Z/2)) and np.allclose(R(Z,.75),(4+Z-Z*Z)/(4-3*Z))
assert np.all((abs(R(Z,.5))<1)==(Z.real<0))
assert np.isclose(R(-4.,.75),-1) and abs(R(-5.,.75))>1 and abs(R(-3.9,.75))<1
X=np.linspace(-12,8,40001)+1e-5;s=X[abs(R(X,.75))<1]
j=np.where(np.diff(s)>.01)[0];print("real stable set, method (dd):",s[0],[(s[i],s[i+1]) for i in j],s[-1])
Y=np.linspace(.01,50,5000)*1j;assert np.all(abs(R(Y,.75))>1)
print("q17A: all checks passed")
