import sympy as sp
x,r,R=sp.symbols('x r R',positive=True); lam=sp.symbols('lam')
L=lambda y:sp.diff((1-x**2)*sp.diff(y,x),x)
P1=x; P3=(5*x**3-3*x)/2
for l,P in ((1,P1),(3,P3)):
    assert sp.expand(L(P)+l*(l+1)*P)==0 and P.subs(x,1)==1 and sp.expand(P-sp.legendre(l,x))==0
y=sp.Function('y')
assert sp.simplify(L(y(x))-((1-x**2)*y(x).diff(x,2)-2*x*y(x).diff(x)))==0
# recurrence tested on the ODE residual of a truncated series built from it
N=12; a=[sp.symbols('a0'),sp.symbols('a1')]
for n in range(N): a.append(a[n]*(n*(n+1)-lam)/((n+1)*(n+2)))
Y=sum(a[n]*x**n for n in range(N+2)); res=sp.expand(L(Y)+lam*Y)
assert all(sp.simplify(res.coeff(x,k))==0 for k in range(N))
# termination
for l in range(7):
    s=[1,0] if l%2==0 else [0,1]
    for n in range(10): s.append(s[n]*sp.Rational(n*(n+1)-l*(l+1),(n+1)*(n+2)))
    assert s[l]!=0 and all(c==0 for c in s[l+1:])
Phi=sp.Rational(2,5)*(r/R*P1-(r/R)**3*P3)
assert sp.simplify(sp.diff(Phi,r,2)+2/r*sp.diff(Phi,r)+L(Phi)/r**2)==0
assert sp.expand(Phi.subs(r,R)-x*(1-x**2))==0
print("Phi =",sp.factor(Phi)); print("all checks passed")
