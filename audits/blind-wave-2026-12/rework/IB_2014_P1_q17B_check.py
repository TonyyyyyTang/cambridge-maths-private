from sympy import *
x,y,w,r,a,V,rho = symbols('x y omega r a V rho', positive=True)
# identity u x omega = grad(u^2/2) - (u.grad)u for a general streamfunction
psi = Function('psi')(x,y); u,v = diff(psi,y), -diff(psi,x); om = diff(v,x)-diff(u,y)
K = (u**2+v**2)/2
assert simplify(v*om-(diff(K,x)-u*diff(u,x)-v*diff(u,y)))==0
assert simplify(-u*om-(diff(K,y)-u*diff(v,x)-v*diff(v,y)))==0
assert simplify(v*om+om*diff(psi,x))==0 and simplify(-u*om+om*diff(psi,y))==0
f = V/3*(4*a/r-r/a)
assert simplify(f.subs(r,a)-V)==0 and simplify(f.subs(r,2*a))==0
om = simplify(diff(r*f,r)/r); assert simplify(om+2*V/(3*a))==0
P = V*r**2/(6*a)-Rational(4,3)*V*a*log(r); assert simplify(-diff(P,r)-f)==0
target = (15-16*log(2))/18*rho*V**2
dp1 = integrate(expand(rho*f**2/r),(r,a,2*a))         # radial momentum, independent route
B = lambda R: -rho*(f**2/2+om*P).subs(r,R)
assert simplify(expand_log(dp1-target,force=True))==0
assert simplify(expand_log(B(2*a)-B(a)-target,force=True))==0
print("omega =",om,"; dp/(rho V^2) =",N(target/rho/V**2)); print("PASS")
