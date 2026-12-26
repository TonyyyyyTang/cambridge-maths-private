import sympy as sp
r,s,a,b,Q,e,d=sp.symbols('r s a b Q epsilon0 delta',positive=True)
rho=3*Q/(4*sp.pi*(b**3-a**3))
E2=Q*(r**3-a**3)/(4*sp.pi*e*r**2*(b**3-a**3)); E3=Q/(4*sp.pi*e*r**2)
z=lambda x:sp.simplify(x)==0
assert z(sp.diff(r**2*E2,r)/r**2-rho/e) and z(E2.subs(r,a)) and z((E2-E3).subs(r,b))
assert z(sp.integrate(rho*4*sp.pi*r**2,(r,a,b))-Q)
p3=Q/(4*sp.pi*e*r); F=sp.integrate(sp.expand(E2),r)
p2=p3.subs(r,b)+F.subs(r,b)-F
assert z(p2.subs(r,a)-3*Q*(a+b)/(8*sp.pi*e*(a*a+a*b+b*b)))
U1=e/2*(sp.integrate(sp.expand(E2**2*4*sp.pi*r**2),(r,a,b))+sp.integrate(E3**2*4*sp.pi*r**2,(r,b,sp.oo)))
U2=sp.integrate(sp.expand(rho*p2*4*sp.pi*r**2),(r,a,b))/2
assert z(U1-U2)                                   # (*) for the finite shell
L=sp.limit(sp.factor(sp.simplify(U2.subs(b,a*(1+d)))),d,0)
assert z(L-Q**2/(8*sp.pi*e*a)) and z(L-Q*sp.limit(sp.simplify(p2.subs(r,a).subs(b,a*(1+d))),d,0)/2)
assert z(sp.diff(L,Q)-Q/(4*sp.pi*e*a))
assert z(sp.limit(U1.subs(b,a*(1+d)),d,0)-L)
print("PASS q16A: Gauss, continuity, phi(a), U1=U2 for finite shell, limit and dU/dQ")
