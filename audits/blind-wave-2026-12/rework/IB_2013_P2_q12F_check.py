import sympy as sp
x,y=sp.symbols('x y',real=True); h,t=sp.symbols('h t',positive=True)
f=x**2*y**2/(x**4+y**4); g=x*y*(x**4-y**4)/(x**4+y**4)
print("f(t,t) =",sp.simplify(f.subs({x:t,y:t})))
r,a=sp.symbols('r a',positive=True)
gp=sp.simplify(g.subs({x:r*sp.cos(a),y:r*sp.sin(a)})/r**2); assert not gp.has(r)
assert all(abs(gp.subs(a,k*0.01).evalf())<=0.5 for k in range(1,628)); print("|g|<=r^2/2 checked")
# first partials on axes from difference quotients, then second at 0
hs=sp.Symbol('hs',real=True)
g1=sp.limit(g.subs(x,hs)/hs,hs,0); g2=sp.limit(g.subs(y,hs)/hs,hs,0)
print("D1g(0,y) =",sp.simplify(g1),"  D2g(x,0) =",sp.simplify(g2))
print("D2D1g(0,0) =",sp.diff(sp.simplify(g1),y),"  D1D2g(0,0) =",sp.diff(sp.simplify(g2),x))
assert sp.simplify(sp.diff(g,x,y).subs(y,0))==1 and sp.simplify(sp.diff(g,x,y).subs(x,0))==-1
print("mixed partial off 0: on x-axis 1, on y-axis -1")
u=sp.exp(x+2*y); m=6
from itertools import product
S={sp.simplify(sp.diff(u,*w)/u) for w in product((x,y),repeat=m)}; print("m=6 distinct derivatives of e^(x+2y):",len(S)); assert len(S)==m+1
