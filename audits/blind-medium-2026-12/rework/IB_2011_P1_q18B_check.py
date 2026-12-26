import sympy as sp
x,X,t=sp.symbols('x xi theta');a,b,g=sp.symbols('a b g')
s=sp.solve([a*p.subs(x,0)+b*sp.diff(p,x).subs(x,0)+g*p.subs(x,1)-sp.diff(p,x,2).subs(x,X) for p in (sp.Integer(1),x,x**2)],[a,b,g]);print(s)
H1=1-(1-t)**2;H2=-(1-t)**2
for f in (x**3,x**4,x**7-2*x**5+x,sp.exp(2*x),sp.sin(3*x)):
    d3=sp.diff(f,x,3).subs(x,t);fp=sp.diff(f,x)
    L=fp.subs(x,X)-fp.subs(x,0)-X*(s[a]*f.subs(x,0)+s[b]*fp.subs(x,0)+s[g]*f.subs(x,1))
    R=sp.integrate(sp.expand(((X-t)*H1+t*H2)*d3),(t,0,X))+sp.integrate(sp.expand(X*H2*d3),(t,X,1))
    assert all(abs(sp.N((L-R).subs(X,v),30))<1e-20 for v in (0,sp.Rational(1,7),sp.Rational(1,2),sp.Rational(9,10),1)),f
B=sp.expand(sp.integrate(sp.expand((X-t)*H1-t*H2),(t,0,X))-sp.integrate(X*H2,(t,X,1)))
print('6*bound =',sp.expand(6*B));assert sp.expand(6*B-(2*X-3*X**2+4*X**3-X**4))==0
print('PASS')
