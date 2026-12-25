import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True); rho=sp.Symbol('rho',positive=True)
X=(x,y,z); grad=lambda s:sp.Matrix([sp.diff(s,q) for q in X])
# (i) unsteady harmonic potential; p from Bernoulli must satisfy Euler
phi=sp.sin(t)*(x**2-y**2)+t**2*x*y*z+sp.exp(-t)*sp.exp(x)*sp.cos(z)
V=x*y+z**3; f=sp.cos(3*t)
assert sp.simplify(sum(sp.diff(phi,q,2) for q in X))==0
u=grad(phi); p=rho*(f-sp.diff(phi,t)-u.dot(u)/2-V)
acc=sp.diff(u,t)+sp.Matrix([sum(u[j]*sp.diff(u[i],X[j]) for j in range(3)) for i in range(3)])
assert (acc+grad(p)/rho+grad(V)).applyfunc(sp.simplify)==sp.zeros(3,1)
print("(i) Euler satisfied by Bernoulli pressure: ok")
# (ii) exact potential flow in a cone: areas w r^2, u_r=-Q/r^2 (towards the apex); pressure by integrating Euler
r,Q,w=sp.symbols('r Q w',positive=True); r2=sp.Symbol('r2',positive=True); d=sp.Symbol('d',positive=True); r1=r2+d
U=-Q/r**2
dp=sp.simplify(sp.integrate(sp.expand(-rho*U*sp.diff(U,r)),(r,r2,r1)))   # p1-p2
S1,S2=w*r1**2,w*r2**2; m=rho*Q*w
assert sp.simplify(S1**2*S2**2*2*rho*dp/(S1**2-S2**2)-m**2)==0
v=dp.subs({rho:2,Q:3,r2:1,d:sp.Rational(1,2)}); print("(ii) cone flow: m formula exact; sample dp (S1>S2) =",v); assert v>0
