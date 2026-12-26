"""Angular momentum on chi_{m,n}, spectrum/degeneracy of the 3D oscillator, and the final chi."""
import itertools
import sympy as sp
x,y,z=X=sp.symbols('x y z',real=True); hb,w,M=sp.symbols('hbar omega M',positive=True)
L3=lambda u:-sp.I*hb*(x*sp.diff(u,y)-y*sp.diff(u,x))
r2=x*x+y*y+z*z
F=sp.Function('F')            # f(r)=F(r^2)
for m in range(4):
    for n in range(3):
        for s in (1,-1):
            u=(x+s*sp.I*y)**m*z**n*F(r2)
            assert sp.simplify(sp.expand((L3(u)-s*m*hb*u).doit()))==0
print("L3 chi = +-m hbar chi: ok for m<4, n<3")
V=M*w**2*r2/2; H=lambda u:-hb**2/(2*M)*sum(sp.diff(u,q,2) for q in X)+V*u
G=sp.exp(-M*w*r2/(2*hb)); b=sp.sqrt(M*w/hb)
h=[lambda t:sp.Integer(1),lambda t:t,lambda t:2*t**2-1]
for a in itertools.product(range(3),repeat=3):
    u=h[a[0]](b*x)*h[a[1]](b*y)*h[a[2]](b*z)*G
    assert sp.simplify((H(u)-hb*w*(sum(a)+sp.Rational(3,2))*u)/G)==0
print("product eigenfunctions: ok")
# multiplicities found from the matrix of H on (polynomials of degree <=D)*exp(-r^2/2), units hbar=omega=M=1
D=5; mons=[e for e in itertools.product(range(D+1),repeat=3) if sum(e)<=D]; idx={e:i for i,e in enumerate(mons)}
A=sp.zeros(len(mons))
for e in mons:                 # e^{r^2/2} H (p e^{-r^2/2}) = -Lap p/2 + x.grad p + 3p/2
    A[idx[e],idx[e]]+=sum(e)+sp.Rational(3,2)
    for k in range(3):
        if e[k]>1:
            f=list(e); f[k]-=2; A[idx[tuple(f)],idx[e]]-=sp.Rational(e[k]*(e[k]-1),2)
for N in range(D+1):
    d=len(mons)-(A-(N+sp.Rational(3,2))*sp.eye(len(mons))).rank()
    assert d==(N+1)*(N+2)//2; print("N",N,"dim eigenspace",d)
chi=(x+sp.I*y)**2*G
assert sp.simplify((L3(chi)-2*hb*chi)/G)==0 and sp.simplify((H(chi)-sp.Rational(7,2)*hb*w*chi)/G)==0
# uniqueness: solve both conditions on quadratic polynomials times G (hbar=omega=M=1)
c=sp.symbols('c0:10'); p=sum(ci*x**e[0]*y**e[1]*z**e[2] for ci,e in zip(c,[e for e in itertools.product(range(3),repeat=3) if sum(e)<=2]))
one={hb:1,w:1,M:1}; g=sp.exp(-r2/2)
eqs=[]
for q in (L3(p*g).subs(one)-2*p*g, H(p*g).subs(one)-sp.Rational(7,2)*p*g): eqs+=sp.Poly(sp.expand(sp.simplify(q/g)),x,y,z).coeffs()
sol=sp.solve(eqs,c,dict=True)[0]; res=sp.factor(p.subs(sol)); print("joint eigenspace:",res); assert len(res.free_symbols&set(c))==1
print("ALL OK")
