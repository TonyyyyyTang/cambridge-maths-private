import sympy as sp
x,y,z,t,w0,rho=sp.symbols('x y z t omega0 rho'); X=(x,y,z); f=sp.Function('f')
curl=lambda v:sp.Matrix([sp.diff(v[2],y)-sp.diff(v[1],z),sp.diff(v[0],z)-sp.diff(v[2],x),sp.diff(v[1],x)-sp.diff(v[0],y)])
D=lambda v,u:sp.Matrix([sp.diff(c,t)+sum(u[i]*sp.diff(c,X[i]) for i in range(3)) for c in v])
u=sp.Matrix([-x,x*f(t),z-1])
assert sum(sp.diff(u[i],X[i]) for i in range(3))==0
W=curl(u); print('vorticity',list(W))
res=(D(W,u)-sp.Matrix([sum(W[i]*sp.diff(c,X[i]) for i in range(3)) for c in u])).applyfunc(sp.simplify)
print('vorticity-equation residual',list(res)); print(sp.dsolve(res[2],f(t)))
U=u.subs(f(t),w0*sp.exp(t)).doit(); p=-rho*(x**2+(z-1)**2)/2
e=(rho*D(U,U)+sp.Matrix([sp.diff(p,q) for q in X])).applyfunc(sp.simplify); print('Euler residual',list(e))
assert e==sp.zeros(3,1); print('PASS')
