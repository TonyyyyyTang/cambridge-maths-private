import sympy as sp, mpmath as mp
x,t,l=sp.symbols('x t lambda')
# recurrence satisfies the ODE up to truncation, for generic lambda
a=[sp.Symbol('a0'),sp.Symbol('a1')]
for k in range(10): a.append(sp.factor(a[k]*(k*(k+1)-l)/((k+1)*(k+2))))
y=sum(a[k]*t**k for k in range(12))
res=sp.Poly(sp.expand((1-t**2)*sp.diff(y,t,2)-2*t*sp.diff(y,t)+l*y),t)
assert all(sp.simplify(res.coeff_monomial(t**k))==0 for k in range(10))
G=(1-2*x*t+x**2)**sp.Rational(-1,2)
assert sp.simplify(x*sp.diff(x*G,x,2)+sp.diff((1-t**2)*sp.diff(G,t),t))==0
# polynomial solutions from recurrence, normalised at 1
P=[]
for n in range(8):
    c={n%2:sp.Integer(1)}
    for k in range(n%2,n,2): c[k+2]=c[k]*sp.Rational(k*(k+1)-n*(n+1),(k+1)*(k+2))
    p=sum(v*t**k for k,v in c.items()); assert sp.degree(p,t)==n if n else True
    assert p.subs(t,1)!=0
    p=sp.expand(p/p.subs(t,1)); assert sp.expand(p.subs(t,-t)-(-1)**n*p)==0; P.append(p)
ser=sp.series(G,x,0,8).removeO()
for n in range(8): assert sp.expand(sp.expand(ser).coeff(x,n)-P[n])==0
for n in range(8):
    for m in range(8):
        assert sp.integrate(sp.expand(P[n]*P[m]),(t,-1,1))==(sp.Rational(2,2*n+1) if n==m else 0)
for X in (0.2,0.7,0.95):
    assert abs(mp.quad(lambda s:1/(1-2*X*s+X*X),[-1,0,0.9,1])-mp.log((1+X)/(1-X))/X)<1e-9
# non-terminating coefficients behave like C/k
lam=3.7; c=1.0; vals=[]
for k in range(0,200000,2):
    c*=(k*(k+1)-lam)/((k+1)*(k+2))
    if k in(1998,19998,199998): vals.append(c*(k+2))
print("k a_k ->",vals); assert abs(vals[-1]-vals[-2])<1e-3 and abs(vals[-1])>1e-3
print("recurrence, identity, parity, generating function to x^7, k_n=2/(2n+1): OK")
