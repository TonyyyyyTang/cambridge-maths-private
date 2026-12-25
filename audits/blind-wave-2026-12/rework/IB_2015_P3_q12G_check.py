import sympy as sp
x,y,c,u,v=sp.symbols('x y c u v')
for F in (sp.sin(u)*sp.exp(v)+u**2*v, u**3*v**2-sp.cos(u*v), sp.log(1+u**2+v**4)):
    g=F.subs({u:x,v:c-x},simultaneous=True)
    rhs=(sp.diff(F,u)-sp.diff(F,v)).subs({u:x,v:c-x},simultaneous=True)
    e=sp.diff(g,x)-rhs
    assert sp.simplify(e)==0 or all(abs(sp.N(e.subs({x:a,c:b})))<1e-12 for a,b in((.3,1.1),(-2.,.7)))
# general chain rule for a map R^2->R^3->R^2
f=sp.Matrix([x*y,sp.sin(x)+y**2,sp.exp(x-y)]); p=sp.symbols('p0:3')
G=sp.Matrix([p[0]*p[1]+p[2]**2,sp.cos(p[0])*p[2]]); s=dict(zip(p,f))
assert sp.simplify(G.subs(s,simultaneous=True).jacobian([x,y])-G.jacobian(p).subs(s,simultaneous=True)*f.jacobian([x,y]))==sp.zeros(2,2)
# polynomial f of degree<=4 with D1f=D2f: solve and check f(x,y)=f(0,x+y)
cs=[];P=0
for i in range(5):
    for j in range(5-i):
        a=sp.Symbol(f'a{i}{j}'); cs.append(a); P+=a*x**i*y**j
sol=sp.solve(sp.Poly(sp.diff(P,x)-sp.diff(P,y),x,y).coeffs(),cs,dict=True)[0]
Q=P.subs(sol); assert len(Q.free_symbols-{x,y})==5
assert sp.expand(Q-Q.subs({x:0,y:x+y},simultaneous=True))==0
print("PASS: g' = D1f - D2f; chain rule matrix product; all quartic solutions satisfy f(x,y)=f(0,x+y) (5 free constants)")
