import sympy as sp
from mpmath import mp,mpf,quad,quadosc,besselj,besseljzero,struveh,pi,diff,nsum,inf,cos,factorial,linspace
mp.dps=20
# Frobenius recurrence reproduces Bessel's equation and J_m
z=sp.symbols('z')
for m in range(4):
    a={0:sp.Rational(1,2**m*sp.factorial(m)),1:0}
    for k in range(2,16): a[k]=-a[k-2]/sp.Integer(k*(k+2*m))
    R=sum(a[k]*z**(k+m) for k in a); res=sp.expand(z**2*R.diff(z,2)+z*R.diff(z)+(z**2-m**2)*R)
    assert sp.Poly(res,z).monoms()[-1][0]>=16+m
    assert abs(sp.N(R.subs(z,1),18)-sp.Float(str(besselj(m,1)),18))<1e-14
for m in range(0,4):
    for t in (mpf('.7'),mpf('3.3')):
        assert abs(diff(lambda s:s**m*besselj(m,s),t)-t**m*besselj(m-1,t))<1e-12
        assert abs(diff(lambda s:s**(-m)*besselj(m,s),t)+t**(-m)*besselj(m+1,t))<1e-12
A=[];js=[]
for n in range(1,41):
    j=besseljzero(0,n); J1=besselj(1,j); I=quad(lambda s:besselj(0,s),linspace(0,j,n+2))
    c=2*I/(j**3*J1**2)
    if n<=6:
        pts=linspace(0,1,n+2)
        direct=quad(lambda r:(1-r)*besselj(0,j*r)*r,pts)/quad(lambda r:besselj(0,j*r)**2*r,pts)
        alt=pi*struveh(0,j)/(j**2*J1); ser=4*sum(besselj(2*k+1,j) for k in range(60))/(j**3*J1**2)
        print(n,mp.nstr(direct,12),mp.nstr(c,12)); assert max(abs(direct-c),abs(alt-c),abs(ser-c))<1e-12
    A.append(c);js.append(j)
for r in (0,.25,.5,.8): 
    s=sum(a*besselj(0,j*r) for a,j in zip(A,js)); print("r",r,"sum40",mp.nstr(s,8),"target",1-r); assert abs(s-(1-r))<1e-2
