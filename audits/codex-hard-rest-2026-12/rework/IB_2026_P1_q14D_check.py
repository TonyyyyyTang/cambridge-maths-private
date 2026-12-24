"""Numerical Biot-Savart for both half-wires against the closed forms; curl/div of total; limits. Units mu0 I/4pi=1."""
import numpy as np, sympy as sp
from scipy.integrate import quad
x,y,z=sp.symbols('x y z',real=True); R=sp.sqrt(x**2+y**2+z**2)
B1=sp.Matrix([-y,x,0])/(x**2+y**2)*(1-z/R); B2=sp.Matrix([-z,0,x])/(x**2+z**2)*(1-y/R)
f1=sp.lambdify((x,y,z),list(B1)); f2=sp.lambdify((x,y,z),list(B2))
def bs(p,d):   # wire x'=s d*sgn ; param s in (0,inf)
    pos,tan=d
    return [quad(lambda s:np.cross(tan,p-s*pos)[i]/np.linalg.norm(p-s*pos)**3,0,np.inf,epsabs=1e-11,limit=300)[0] for i in range(3)]
rng=np.random.default_rng(1); e=0
for _ in range(12):
    p=rng.uniform(-2,2,3)
    e=max(e,np.abs(np.array(bs(p,(np.array([0,0,-1.]),np.array([0,0,1.]))))-f1(*p)).max(),
            np.abs(np.array(bs(p,(np.array([0,-1.,0]),np.array([0,-1.,0]))))-f2(*p)).max())
print("max |quadrature - formula| =",e); assert e<1e-7
B=B1+B2; X=(x,y,z)
curl=sp.Matrix([sp.diff(B[(i+2)%3],X[(i+1)%3])-sp.diff(B[(i+1)%3],X[(i+2)%3]) for i in range(3)]); div=sum(sp.diff(B[i],X[i]) for i in range(3))
F=sp.lambdify(X,list(curl)+[div]); m=max(np.abs(F(*rng.uniform(-2,2,3))).max() for _ in range(50))
print("max |curl B|,|div B| off wire =",m); assert m<1e-8
b=B.subs({x:0,y:1}).applyfunc(sp.simplify); print("B(0,1,z)=",list(b)); assert b[1]==0 and b[2]==0
fx=lambda Z: sum(np.array(f(0.,1.,Z))[0] for f in (f1,f2))
for Z in (1e2,1e3,1e4): print(Z,"Bx*z =",fx(Z)*Z," Bx(-z) =",fx(-Z))
assert abs(fx(1e4)*1e4+1)<1e-3 and abs(fx(-1e4)+2)<2e-4 and abs((fx(-1e3)+2)*1e3-1)<1e-2
print("ALL OK")
