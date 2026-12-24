import sympy as sp
x,y,z,t,nu=sp.symbols('x y z t nu',positive=True); X=(x,y,z)
curl=lambda a:[sp.diff(a[2],y)-sp.diff(a[1],z),sp.diff(a[0],z)-sp.diff(a[2],x),sp.diff(a[1],x)-sp.diff(a[0],y)]
lap=lambda f:sum(sp.diff(f,c,2) for c in X)
adv=lambda a,f:sum(a[i]*sp.diff(f,X[i]) for i in range(3))
# (c): generic divergence-free u = curl Psi, Psi arbitrary functions
Psi=[sp.Function('P%d'%i)(x,y,z,t) for i in range(3)]
u=curl(Psi); w=curl(u)
lhs=curl([sp.diff(u[i],t)+adv(u,u[i])-nu*lap(u[i]) for i in range(3)])
for i in range(3):
    assert sp.expand((lhs[i]-(sp.diff(w[i],t)+adv(u,w[i])-adv(w,u[i])-nu*lap(w[i]))).doit())==0
print('(c) identity verified for u=curl Psi')
# (b),(d) in Cartesians
O=sp.Function('Omega'); r=sp.Symbol('r',positive=True); R=sp.sqrt(x*x+y*y)
U=[-y*O(R,t),x*O(R,t),0]
W=curl(U); om=2*O(r,t)+r*sp.diff(O(r,t),r)
f=lambda e: sp.simplify(e.doit())
test=sp.exp(-r**2*(1+t))+r**4*t
sub=lambda e: e.replace(O,lambda a,b: test.subs({r:a,t:b},simultaneous=True)).doit()
assert sp.simplify(sub(W[2])-sub(om).subs(r,R))==0
assert sp.simplify(sub(adv(U,W[2])))==0 and all(sp.diff(c,z)==0 for c in U)
print('(b) omega_z=2Omega+r Omega\', (u.grad)omega=0, (omega.grad)u=0')
# (e)
a=sp.Symbol('a'); xi=sp.Symbol('xi',positive=True); F=sp.Function('F')
g=F(r/sp.sqrt(nu*t))
P=lambda w: sp.diff(w,t)-nu/r*sp.diff(r*sp.diff(w,r),r)
s=sp.Symbol('s',positive=True)
# general solution: xi F' = C exp(-xi^2/4)
Fp=sp.exp(-xi**2/4)/xi
assert sp.simplify(sp.diff(Fp,xi)+(1/xi+xi/2)*Fp)==0
wE=-sp.expint(1,r**2/(4*nu*t))/2       # = int^xi e^{-s^2/4}/s ds
assert sp.simplify(sp.diff(wE.subs(r,xi*sp.sqrt(nu*t)),xi)-Fp)==0
assert sp.simplify(sp.expand_func(P(wE)).rewrite(sp.exp))==0
assert sp.simplify(P(sp.exp(-r**2/(4*nu*t))/t))==0
print('(e) E1 similarity solution and Lamb-Oseen t^-1 exp(-xi^2/4) satisfy PDE')
G=sp.exp(-xi)*xi**3+xi**5    # arbitrary profile: PDE residual*t depends on xi only and equals -ODE
res=sp.simplify((t*P(G.subs(xi,r/sp.sqrt(nu*t)))).doit().subs(r,xi*sp.sqrt(nu*t)))
ode=sp.diff(G,xi,2)+(1/xi+xi/2)*sp.diff(G,xi)
assert sp.simplify(res+ode)==0; print('OK')
