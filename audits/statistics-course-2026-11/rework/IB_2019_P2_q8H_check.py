import sympy as sp
x,a=sp.symbols('x a'); th=sp.symbols('theta')
for n in range(0,8):
    for s in range(n+1):
        k=x**s*(1-x)**(n-s); Z=sp.integrate(sp.expand(k),(x,0,1)); post=sp.expand(k/Z)
        assert Z==sp.beta(s+1,n-s+1).rewrite(sp.gamma).simplify()
        risk=sp.expand(sp.integrate(sp.expand((x-a)**2*post),(x,0,1)))
        assert sp.solve(sp.diff(risk,a),a)==[sp.Rational(s+1,n+2)] and sp.diff(risk,a,2)==2
    pm=[sp.binomial(n,s)*th**s*(1-th)**(n-s) for s in range(n+1)]
    m=sp.expand(sum(sp.Rational(s+1,n+2)*pm[s] for s in range(n+1)))
    assert sp.expand(m-(n*th+1)/sp.Integer(n+2))==0
    assert sp.integrate(m,(th,0,1))==sp.Rational(1,2)
print("PASS posterior Beta(S+1,n-S+1); Bayes estimate (S+1)/(n+2); mean (n theta+1)/(n+2); prior average 1/2")
