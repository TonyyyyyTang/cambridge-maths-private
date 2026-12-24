from fractions import Fraction as F
from math import factorial
import mpmath as mp
import sympy as sp
# sum a_m y_{n+m} = h sum b_m f_{n+m}
P=([F(1,2),-3,F(3,2),1],[0,0,3,0])
C=([F(-2,11),F(9,11),F(-18,11),1],[0,0,0,F(6,11)])
def c(a,b,k):
    s=sum(F(a[m])*F(m)**k for m in range(4))
    if k: s-=k*sum(F(b[m])*F(m)**(k-1) for m in range(4))
    return s/factorial(k)
for name,M in (("P",P),("C",C)):
    print(name,[str(c(*M,k)) for k in range(6)])
cP,cC=c(*P,4),c(*C,4)
assert all(c(*M,k)==0 for M in (P,C) for k in range(4))
assert (cP,cC)==(F(1,4),F(-3,22))
assert abs(cC/(cP-cC))==F(6,17); print("ratio",cC/(cP-cC))
w=sp.symbols('w')
rP=w**3+sp.Rational(3,2)*w**2-3*w+sp.Rational(1,2); rC=11*w**3-18*w**2+9*w-2
print("rho_P",sp.factor(rP),[sp.N(r,6) for r in sp.roots(rP,w)])
print("rho_C",sp.factor(rC),[sp.N(abs(r),6) for r in sp.roots(rC,w)])
# nonlinear test: y'=-2 t y^2, y=1/(1+t^2), exact back values, implicit corrector solved exactly
mp.mp.dps=60
y=lambda t:1/(1+t*t); f=lambda t,u:-2*t*u*u
t2=mp.mpf(7)/10
d4=mp.diff(y,t2,4)
for h in [mp.mpf(1)/10**k for k in (2,3,4,5)]:
    y0,y1,y2=y(t2-2*h),y(t2-h),y(t2); t3=t2+h
    p=-y0/2+3*y1-mp.mpf(3)/2*y2+3*h*f(t2,y2)
    q=mp.findroot(lambda u:u-(2*y0-9*y1+18*y2+6*h*f(t3,u))/11,p)
    q1=(2*y0-9*y1+18*y2+6*h*f(t3,p))/11   # one PECE correction
    e=abs(y(t3)-q)
    print("h",mp.nstr(h,3),"errP/h^4y4",mp.nstr((y(t3)-p)/h**4/d4,8),"errC/h^4y4",mp.nstr((y(t3)-q)/h**4/d4,8),
      "err/|P-C|",mp.nstr(e/abs(p-q),8),"PECE",mp.nstr(abs(y(t3)-q1)/abs(p-q1),8))
print("targets 1/4, -3/22 =",mp.nstr(-mp.mpf(3)/22,8),", 6/17 =",mp.nstr(mp.mpf(6)/17,8))
