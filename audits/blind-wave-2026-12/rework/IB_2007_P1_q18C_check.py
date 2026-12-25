import sympy as sp, itertools
t=sp.symbols('t',positive=True)
for n in range(2,7):
    E1=E2=V1=V2=0; phi=t*(1-t)
    for x in itertools.product((0,1),repeat=n):
        s=sum(x); p=t**s*(1-t)**(n-s)
        f1=x[0]*(1-x[1]); f2=sp.Rational(n,n-1)*sp.Rational(s,n)*(1-sp.Rational(s,n))
        E1+=p*f1;E2+=p*f2;V1+=p*f1**2;V2+=p*f2**2
    assert sp.expand(E1-phi)==0 and sp.expand(E2-phi)==0
    d=sp.lambdify(t,sp.expand(V1-V2)); assert all(d(k/50)>0 for k in range(1,50))
    for s in range(n+1):
        L=t**s*(1-t)**(n-s); post=sp.integrate(sp.expand(L*phi),(t,0,1))/sp.integrate(sp.expand(L),(t,0,1))
        ph=sp.Rational(s*(n-s),n*n)
        assert post==sp.Rational((s+1)*(n-s+1),(n+2)*(n+3))==(n*n*ph+n+1)/((n+2)*(n+3))
        # MLE: grid maximiser of the likelihood
        g=max(range(0,1001),key=lambda k:(k/1000)**s*(1-k/1000)**(n-s))/1000
        assert abs(g*(1-g)-float(ph))<2e-3
    print("n =",n,"unbiased, smaller variance, Bayes estimate, MLE: ok")
