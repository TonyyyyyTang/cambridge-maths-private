import sympy as sp, mpmath as mp
x=sp.symbols('x',real=True); pi=sp.pi
f=1-2*x; Fz=x*(1-x)
for n in range(1,7):
    b=2*sp.integrate(f*sp.sin(n*pi*x),(x,0,1)); B=2*sp.integrate(Fz*sp.sin(n*pi*x),(x,0,1))
    assert sp.simplify(b-sp.Rational(2*(1+(-1)**n),n)/pi)==0
    assert sp.simplify(B-sp.Rational(4*(1-(-1)**n),n**3)/pi**3)==0
    y=sp.exp(-x)*sp.sin(n*pi*x); assert sp.simplify(-y.diff(x,2)-2*y.diff(x)-(n**2*pi**2+1)*y)==0
    for m in range(1,5):
        assert sp.simplify(sp.integrate(sp.exp(2*x)*sp.expand(y*sp.exp(-x)*sp.sin(m*pi*x)),(x,0,1))-(sp.Rational(1,2) if m==n else 0))==0
Y=sp.exp(-x)*(1-2*x-sp.cosh(x)+sp.coth(sp.Rational(1,2))*sp.sinh(x))
assert sp.simplify((-Y.diff(x,2)-2*Y.diff(x)-sp.exp(-x)*f).rewrite(sp.exp))==0
assert Y.subs(x,0)==0 and abs(sp.N(Y.subs(x,1),30))<1e-25
yl=sp.lambdify(x,Y,'mpmath')
for X in (.1,.3,.5,.77):
    ser=mp.exp(-X)*sum(2/(mp.pi*m*(1+4*m*m*mp.pi**2))*mp.sin(2*m*mp.pi*X) for m in range(1,3000))
    print(X,yl(X),ser); assert abs(yl(X)-ser)<1e-7
print("ok")
