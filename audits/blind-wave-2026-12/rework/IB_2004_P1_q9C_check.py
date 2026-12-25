import sympy as sp
x,y,t,R=sp.symbols('x y t R',positive=True)
u=y/(x**2+y**2); v=-x/(x**2+y**2)
assert sp.simplify(sp.diff(u,x)+sp.diff(v,y))==0
# rebuild psi by integration along a path and compare with the claim
psi=sp.log(x**2+y**2)/2
assert sp.simplify(sp.diff(psi,y)-u)==0 and sp.simplify(-sp.diff(psi,x)-v)==0
s=sp.symbols('s',positive=True)
got=sp.integrate(s/(x**2+s**2),(s,1,y))+sp.integrate(s/(1+s**2),(s,1,x))
assert abs(sp.N((got-(psi-sp.log(2)/2)).subs({x:2.3,y:0.7})))<1e-12
c={x:R*sp.cos(t),y:R*sp.sin(t)}
flux=sp.integrate(sp.simplify((u*sp.cos(t)+v*sp.sin(t)).subs(c)*R),(t,0,2*sp.pi))
circ=sp.integrate(sp.simplify((-u*sp.sin(t)+v*sp.cos(t)).subs(c)*R),(t,0,2*sp.pi))
assert flux==0 and circ==-2*sp.pi
print("flux",flux,"circulation",circ,"PASS q9C")
