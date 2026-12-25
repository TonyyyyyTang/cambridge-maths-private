import sympy as sp, numpy as np
from fractions import Fraction as Q
x=sp.symbols('x',real=True)
for n in (1,2,5,9):
    assert 2*sp.integrate(1-n*x,(x,0,sp.Rational(1,n)))==sp.Rational(1,n)
print("spike: sup 1, L1 norm 1/n")
f=lambda n,x: np.clip(n*x,0,1)
X=np.linspace(-1,1,2000001)
for n,m in ((2,5),(3,30),(10,400)):
    v=np.trapezoid(abs(f(n,X)-f(m,X)),X) if hasattr(np,'trapezoid') else np.trapz(abs(f(n,X)-f(m,X)),X)
    assert abs(v-abs(1/(2*n)-1/(2*m)))<1e-6
print("ramp: ||f_n-f_m||_1 = |1/2n-1/2m|")
# distance from ramps to a given continuous function stays bounded away from 0: try best continuous candidates (ramps f_N)
print("sup-distance ||f_n-f_2n||_inf:",[round(abs(f(n,X)-f(2*n,X)).max(),6) for n in (2,8,64)])
# R^n equivalence: constants from the proof for a sample norm
rng=np.random.default_rng(0); A=rng.normal(size=(5,3)); N=lambda v:abs(A@v).sum(0)
S=rng.normal(size=(3,200000)); S/=np.linalg.norm(S,axis=0)
B=np.sqrt((N(np.eye(3))**2).sum()); print("sample norm on S^2: min",N(S).min(),"max",N(S).max(),"<= B =",B); assert N(S).max()<=B and N(S).min()>0
