import sympy as sp
x=sp.symbols('x',positive=True);h=sp.Rational(1,2)
p=[sp.expand(sp.simplify((-1)**n*x**(-h)*sp.exp(x)*sp.diff(x**(n+h)*sp.exp(-x),x,n))) for n in range(8)]
print(p[:3]);assert p[2]==x**2-5*x+sp.Rational(15,4)
ip=lambda f,g:sp.simplify(sum(c*sp.gamma(m[0]+sp.Rational(3,2)) for m,c in sp.Poly(f*g,x).terms()))
for n in range(8):
    assert sp.Poly(p[n],x).degree()==n and sp.Poly(p[n],x).LC()==1
    for m in range(n+1): assert sp.simplify(ip(p[n],p[m])-(sp.factorial(n)*sp.gamma(n+sp.Rational(3,2)) if m==n else 0))==0
for n in range(1,7): assert sp.expand(p[n+1]-(x-2*n-sp.Rational(3,2))*p[n]+n*(n+h)*p[n-1])==0
print('PASS')
