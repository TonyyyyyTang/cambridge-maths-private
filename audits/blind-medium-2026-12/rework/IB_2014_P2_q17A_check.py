import sympy as sp
r,h,m,e,eps,s=sp.symbols('r hbar m e epsilon s',positive=True)
a=4*sp.pi*eps*h**2/(m*e**2)
A_=sp.symbols('A_',positive=True)
for l in range(0,6):
    R=r**l*sp.exp(-r/(a*(l+1))); E=-e**2/(8*(l+1)**2*sp.pi*eps*a)
    res=-h**2/(2*m*r**2)*sp.diff(r**2*sp.diff(R,r),r)+h**2*l*(l+1)/(2*m*r**2)*R-e**2/(4*sp.pi*eps*r)*R-E*R
    assert sp.simplify(res/R)==0
    N=sp.integrate(r**(2*l+2)*sp.exp(-2*r/(A_*(l+1))),(r,0,sp.oo))
    A2=sp.Integer(2)**(2*l+3)/(A_**(2*l+3)*sp.factorial(2*l+2)*(l+1)**(2*l+3))
    assert sp.simplify(N*A2-1)==0
    # probability inside s=r_p/a, exact, units a=1; compare with leading term
    A21=A2.subs(A_,1); p=sp.integrate(r**(2*l+2)*sp.exp(-2*r/(l+1)),(r,0,s))*A21
    C=sp.factorial(2*l+3)*(l+1)**(2*l+3); lead=sp.Integer(2)**(2*l+3)/C*s**(2*l+3)
    v=[sp.N((p/lead).subs(s,q),20,maxn=2000) for q in (sp.Rational(1,100),sp.Rational(1,10000))]
    slope=-sp.Rational(2*l+3,(l+2)*(l+1))
    assert abs((v[1]-1)*10000-slope)<1e-3
    print("l=%d ODE, norm OK; C=%s; P/lead at s=1e-2,1e-4: %.8f %.8f"%(l,C,v[0],v[1]))
