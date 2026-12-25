import sympy as sp, random
from mpmath import mp, mpf, sqrt
mp.dps=400; random.seed(2)
x,a=sp.symbols('x a',positive=True); f=x**3/3-a*x
assert sp.simplify(x-f.diff(x)/f.diff(x,2)-(x+a/x)/2)==0
assert sp.expand(3*(f-f.subs(x,sp.sqrt(a)))-(x-sp.sqrt(a))**2*(x+2*sp.sqrt(a)))==0
F=lambda z,A:z**3/3-A*z
n1=n2=0
for _ in range(3000):
    A=mpf(random.choice([1,random.uniform(1,3),random.uniform(1,200)])); z0=z=mpf(random.choice([1,random.uniform(1,3),random.uniform(1,300)])); s=sqrt(A)
    q=abs(z0**2-A)/4; rho=(z0-s)/(z0+s)
    for k in range(8):
        e=abs(z-s); tol=mpf(10)**-380
        assert z>=1
        if q<1:
            assert e<=2*q**(2**k)+tol; assert F(z,A)-F(s,A)<=4*q**(2**(k+1))+tol; n1+=1
        w=rho**(2**k); assert abs((z-s)-2*s*w/(1-w))<=mpf(10)**-370*(1+z)   # exact formula, every x0>=1
        assert e<=2*(abs(z0-s)/2)**(2**k)+tol
        if k>=1: assert e<=mpf(2)**(1-k)*(z0-s)**2/(2*z0)+tol
        n2+=1; z=(z+A/z)/2
print('bound (|x0^2-a|<4) tested',n1,'times; exact formula tested',n2,'times')
# general bound of (a) in one dimension on f(x)=x^2+ (sin x)/2: f''=2-sin(x)/2 in [1.5,2.5], |f'''|<=1/2
from mpmath import sin,cos,findroot
m,M=mpf(3)/2,mpf(1)/2; g=lambda z:2*z+cos(z)/2; xs=findroot(g,-0.2); h=lambda z:z*z+sin(z)/2
for z0 in(-8,-3,0,2,4):
    z=mpf(z0); q=M*abs(g(z))/(2*m*m)
    for k in range(6):
        assert h(z)-h(xs)<=2*m**3/M**2*q**(2**(k+1))+mpf(10)**-350; z-=g(z)/(2-sin(z)/2)
print('OK')
