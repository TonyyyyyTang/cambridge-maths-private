import sympy as sp
x,y,u,v,t=sp.symbols('x y u v t',real=True)
psi=2*u
assert sp.diff(psi,u,2)+sp.diff(psi,v,2)==0 and psi.subs(u,-sp.Rational(1,2))==-1 and psi.subs(u,sp.Rational(1,2))==1
phi=2*x/(x**2+y**2)
assert sp.simplify(sp.diff(phi,x,2)+sp.diff(phi,y,2))==0
for c,val in((-1,-1),(1,1)):
    assert sp.simplify(phi.subs({x:c+sp.cos(t),y:sp.sin(t)})-val)==0
assert sp.simplify(sp.re(sp.expand_complex(2/(x+sp.I*y)))-phi)==0
# |phi|<1 in D, and D -> strip
import random
random.seed(0);k=0
while k<20000:
    a,b=random.uniform(-6,6),random.uniform(-6,6)
    if (a-1)**2+b*b>1 and (a+1)**2+b*b>1:
        k+=1; assert abs(2*a/(a*a+b*b))<1
# non-uniqueness without a boundedness condition
w=sp.sin(2*sp.pi*u)*sp.exp(2*sp.pi*v)
assert sp.simplify(sp.diff(w,u,2)+sp.diff(w,v,2))==0 and w.subs(u,sp.Rational(1,2))==0 and w.subs(u,-sp.Rational(1,2))==0
print("PASS")
