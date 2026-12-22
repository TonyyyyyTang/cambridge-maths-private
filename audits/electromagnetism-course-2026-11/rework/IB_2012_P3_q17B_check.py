"""Blind-audit check for IB/2012/P3/q17B: box modes, walls, frequency, divergence constraint."""
import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True)
a,c=sp.symbols('a c',positive=True)
l,m,n=sp.symbols('l m n',integer=True,positive=True)
f0,g0,h0,w=sp.symbols('f0 g0 h0 omega')
X=(x,y,z); k=[l*sp.pi/a,m*sp.pi/a,n*sp.pi/a]
S=[sp.sin(k[i]*X[i]) for i in range(3)]; C=[sp.cos(k[i]*X[i]) for i in range(3)]
T=sp.exp(-sp.I*w*t)
# general f,g,h: tangential components vanish on all six walls
f,g,h=[sp.Function(s) for s in 'fgh']
G=[f(x)*S[1]*S[2]*T, g(y)*S[0]*S[2]*T, h(z)*S[0]*S[1]*T]
for i in range(3):
    for wall in (0,a):
        for j in range(3):
            v=sp.simplify(G[j].subs(X[i],wall))
            if j!=i: assert v==0
            else: assert v!=0      # normal component is not constrained
# specific modes
E=[f0*C[0]*S[1]*S[2]*T, g0*S[0]*C[1]*S[2]*T, h0*S[0]*S[1]*C[2]*T]
w2=sp.pi**2*c**2*(l**2+m**2+n**2)/a**2
for comp in E:
    box=sp.diff(comp,t,2)/c**2-sum(sp.diff(comp,q,2) for q in X)
    r=sp.simplify(box/comp)
    assert sp.simplify(r-(-w**2/c**2+w2/c**2))==0
    assert sp.simplify(r.subs(w,sp.sqrt(w2)))==0
div=sum(sp.diff(E[i],X[i]) for i in range(3))
assert sp.simplify(div+sp.pi/a*(l*f0+m*g0+n*h0)*S[0]*S[1]*S[2]*T)==0
# With the constraint, B=curl E/(i omega) completes a full vacuum Maxwell solution, B.n=0 on walls
def curl(F): return [sp.diff(F[2],y)-sp.diff(F[1],z),sp.diff(F[0],z)-sp.diff(F[2],x),sp.diff(F[1],x)-sp.diff(F[0],y)]
sub={h0:-(l*f0+m*g0)/n}
Ec=[e.subs(sub) for e in E]; B=[b/(sp.I*w) for b in curl(Ec)]
assert sp.simplify(sum(sp.diff(B[i],X[i]) for i in range(3)))==0
cb=curl(B)
for i in range(3):
    assert sp.simplify(curl(Ec)[i]+sp.diff(B[i],t))==0
    assert sp.simplify((cb[i]-sp.diff(Ec[i],t)/c**2).subs(w,sp.sqrt(w2)))==0
    for wall in (0,a): assert sp.simplify(B[i].subs(X[i],wall))==0
print("PASS IB/2012/P3/q17B: walls, omega^2=(pi c/a)^2(l^2+m^2+n^2), l f0+m g0+n h0=0, full Maxwell")
