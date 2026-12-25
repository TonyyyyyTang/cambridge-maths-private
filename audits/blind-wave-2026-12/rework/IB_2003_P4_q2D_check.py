import sympy as sp
r,t,c,w,A=sp.symbols('r t c omega A',positive=True)
f,g=sp.Function('f'),sp.Function('g')
pde=lambda u: sp.diff(u,t,2)-c**2*sp.diff(r*u,r,2)/r
assert sp.simplify(pde((f(r+c*t)+g(r-c*t))/r).doit())==0
u=A*c/(w*r)*sp.sin(w*r/c)*sp.sin(w*t)
assert sp.simplify(pde(u))==0
assert sp.simplify(sp.limit(u,r,0)-A*sp.sin(w*t))==0
# independent route: regular d'Alembert solution [F(ct+r)-F(ct-r)]/r with 2F'(s)=A sin(ws/c)
s=sp.symbols('s',real=True)
F=sp.integrate(A*sp.sin(w*s/c)/2,s)
u2=(F.subs(s,c*t+r)-F.subs(s,c*t-r))/r
assert sp.simplify(sp.expand_trig(sp.expand(u2-u)))==0
# the second separated solution cos(kr)/r solves the PDE but is singular at 0
v=sp.cos(w*r/c)/r*sp.sin(w*t)
assert sp.simplify(pde(v))==0 and sp.limit(sp.cos(w*r/c)/r,r,0)==sp.oo
print("PASS: PDE, limit at origin, agreement with regular d'Alembert solution, singular mode excluded")
