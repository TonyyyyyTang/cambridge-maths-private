import sympy as sp
x,t=sp.symbols('x t')
r=sp.sqrt(1-x**2)
y=sp.Function('y')(x); n=sp.symbols('n')
sl=sp.diff(r*sp.diff(y,x),x)+n**2*y/r
assert sp.simplify(sl*r-((1-x**2)*y.diff(x,2)-x*y.diff(x)+n**2*y))==0
print("Sturm-Liouville form equals (dagger)/sqrt(1-x^2)")
def polysol(k,d=9):
    # every polynomial of degree <= d solving (dagger), by linear algebra
    c=sp.symbols('c0:%d'%(d+1)); p=sum(c[i]*x**i for i in range(d+1))
    e=sp.Poly(sp.expand((1-x**2)*p.diff(x,2)-x*p.diff(x)+k**2*p),x)
    A=sp.Matrix([[co.coeff(ci) for ci in c] for co in e.all_coeffs()])
    N=A.nullspace(); assert len(N)==1
    return sp.expand(sum(N[0][i]*x**i for i in range(d+1)))
P=[polysol(k) for k in range(7)]
for k,p in enumerate(P):
    q=sp.expand(p/p.subs(x,1))
    assert sp.degree(q,x)==k if k else q==1
    for v in (0.123,-0.77,0.95):
        assert abs(float(q.subs(x,v))-float(sp.cos(k*sp.acos(v))))<1e-12
print("polynomial solution space is 1-dim, degree n, equal to cos(n arccos x) after scaling, n=0..6")
for i in range(7):
    for j in range(7):
        I=sp.integrate(sp.expand(sp.cos(i*t)*sp.cos(j*t)).rewrite(sp.exp).expand(),(t,0,sp.pi))
        I2=sp.integrate(sp.expand((P[i]*P[j]).subs(x,sp.cos(t))),(t,0,sp.pi))/(P[i].subs(x,1)*P[j].subs(x,1))
        exp=0 if i!=j else (sp.pi if i==0 else sp.pi/2)
        assert sp.simplify(I2-exp)==0
print("weighted inner products: 0 (n!=m), pi (n=m=0), pi/2 (n=m>=1)")
