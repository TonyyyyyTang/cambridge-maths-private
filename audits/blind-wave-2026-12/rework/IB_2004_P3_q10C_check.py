import sympy as sp
t,g,h,b,rho,A,s=sp.symbols('t g h b rho A s',positive=True)
z=sp.Function('zeta')(t); zd=z.diff(t)
# unsteady Bernoulli between the two free surfaces, arc length s from midpoint of a tube with base length b
phi=zd*s; s2=h+b/2+z; s1=-(h+b/2)+z     # displaced column keeps length 2h+b
B=lambda S,H: sp.diff(phi,t).subs(s,S)+sp.diff(phi,s)**2/2+g*H
eq=sp.expand(B(s2,h+z)-B(s1,h-z))
assert sp.simplify(eq-(2*h+b)*z.diff(t,2)-2*g*z)==0
assert sp.simplify(eq.subs(b,0)/2-(h*z.diff(t,2)+g*z))==0
# independent: energy conservation, PE by integrating rho g y over each arm
yy=sp.symbols('y')
E=rho*A*(2*h+b)*zd**2/2+rho*A*g*(sp.integrate(yy,(yy,0,h+z))+sp.integrate(yy,(yy,0,h-z)))
assert sp.simplify(E.diff(t)-rho*A*zd*((2*h+b)*z.diff(t,2)+2*g*z))==0
print("PASS")
