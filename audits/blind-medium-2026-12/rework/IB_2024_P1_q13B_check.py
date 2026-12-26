from sympy import *
x,k=symbols('x xi',positive=True)
# explicit case
GL=-cosh(x)*cosh(1-k)/sinh(1); GR=-cosh(1-x)*cosh(k)/sinh(1)
z=lambda e: simplify(expand(e.rewrite(exp)))==0
assert z(diff(GL,x,2)-GL) and z(diff(GR,x,2)-GR)
assert diff(GL,x).subs(x,0)==0 and diff(GR,x).subs(x,1)==0
assert z((GL-GR).subs(x,k)) and z((diff(GR,x)-diff(GL,x)).subs(x,k)-1)
y=-x+(cosh(x)-cosh(1-x))/sinh(1)
assert z(diff(y,x,2)-y-x) and z(diff(y,x).subs(x,0)) and z(diff(y,x).subs(x,1))
# integral of the Green function against the source, numerically
from mpmath import quad,mp
g=lambdify((x,k),GL,'mpmath'); h=lambdify((x,k),GR,'mpmath'); Y=lambdify(x,y,'mpmath')
for a in (0.1,0.37,0.8):
    I=quad(lambda s:h(a,s)*s,[0,a])+quad(lambda s:g(a,s)*s,[a,1]); assert abs(I-Y(a))<1e-12
# general c = 1/W with nonzero alpha: constant alpha=1, beta=-2: roots 1,-2
y1=2*exp(x)+exp(-2*x); y2=2*exp(x-1)+exp(-2*(x-1))
for f in (y1,y2): assert simplify(diff(f,x,2)+diff(f,x)-2*f)==0
assert diff(y1,x).subs(x,0)==0 and diff(y2,x).subs(x,1)==0
W=(y1*diff(y2,x)-y2*diff(y1,x)).subs(x,k)
L=y1*y2.subs(x,k)/W; R=y2*y1.subs(x,k)/W
assert simplify((diff(R,x)-diff(L,x)).subs(x,k)-1)==0
# finite differences: -> independent check of that Green function (weak form with source f=1+x)
import numpy as np
n=4000; X=np.linspace(0,1,n+1); d=1/n
from scipy.linalg import solve_banded
lo=np.full(n+1,1/d**2-1/(2*d)); up=np.full(n+1,1/d**2+1/(2*d)); di=np.full(n+1,-2/d**2-2.0)
up[0]=2/d**2; lo[n]=2/d**2
ab=np.zeros((3,n+1)); ab[0,1:]=up[:-1]; ab[1]=di; ab[2,:-1]=lo[1:]
u=solve_banded((1,1),ab,1+X); l=lambdify((x,k),L,'mpmath'); r=lambdify((x,k),R,'mpmath')
a=0.25; I=quad(lambda s:r(a,s)*(1+s),[0,a])+quad(lambda s:l(a,s)*(1+s),[a,1])
print("FD",u[n//4],"Green",I); assert abs(u[n//4]-I)<1e-5
print("PASS")
