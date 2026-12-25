import sympy as sp
x,y,z,t,s=sp.symbols('x y z t s',real=True); b,W0,al=sp.symbols('beta Omega0 alpha',real=True); V=(x,y,z)
curl=lambda F:sp.Matrix([sp.diff(F[2],y)-sp.diff(F[1],z),sp.diff(F[0],z)-sp.diff(F[2],x),sp.diff(F[1],x)-sp.diff(F[0],y)])
adv=lambda a,F:sp.Matrix([sum(a[j]*sp.diff(F[i],V[j]) for j in range(3)) for i in range(3)])
div=lambda F:sum(sp.diff(F[i],V[i]) for i in range(3))
# general identity: curl(u_t+u.grad u) = w_t+u.grad w - w.grad u for arbitrary u=curl A (div-free)
A=sp.Matrix([sp.Function(f'A{i}')(x,y,z,t) for i in range(3)]); u=curl(A); w=curl(u)
assert (curl(u.diff(t)+adv(u,u))-(w.diff(t)+adv(u,w)-adv(w,u))).applyfunc(sp.expand)==sp.zeros(3,1)
Om=sp.Function('Omega')(t); u=sp.Matrix([-b*x-Om*y,-b*y+Om*x,2*b*z]); w=curl(u)
assert div(u)==0 and w==sp.Matrix([0,0,2*Om])
eq=(w.diff(t)+adv(u,w)-adv(w,u))[2]; sol=sp.dsolve(eq,Om,ics={Om.subs(t,0):W0}); print(sol)
O=sol.rhs; U=u.subs(Om,O); assert sp.simplify(curl(U.diff(t)+adv(U,U)))==sp.zeros(3,1)   # so a pressure exists
ph=al+sp.integrate(W0*sp.exp(2*b*s),(s,0,t),conds='none') if False else al+W0*(sp.exp(2*b*t)-1)/(2*b)
X=sp.Matrix([sp.exp(-b*t)*sp.cos(ph),sp.exp(-b*t)*sp.sin(ph),sp.exp(2*b*t)])
assert (X.diff(t)-U.subs(dict(zip(V,X)),simultaneous=True)).applyfunc(sp.simplify)==sp.zeros(3,1)
assert X.subs(t,0)==sp.Matrix([sp.cos(al),sp.sin(al),1]); a2=sp.simplify(X[0]**2+X[1]**2); assert sp.simplify(a2*X[2]-1)==0
G=sp.simplify(sp.integrate(sp.simplify(U.subs(dict(zip(V,X)),simultaneous=True).dot(X.diff(al))),(al,0,2*sp.pi)))
print('a^2 =',a2,' circulation =',G); assert sp.simplify(G-2*sp.pi*W0)==0; print('ALL PASS')
