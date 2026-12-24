import sympy as s
r,t,a,U,V,rho,rs,g,R=s.symbols('r theta a U Udot rho rho_s g R',positive=True)
ph=-U*a**3*s.cos(t)/(2*r**2)
ur=s.diff(ph,r); ut=s.diff(ph,t)/r
lap=s.diff(r**2*ur,r)/r**2+s.diff(s.sin(t)*s.diff(ph,t),t)/(r**2*s.sin(t))
assert s.simplify(lap)==0 and s.simplify(ur.subs(r,a)-U*s.cos(t))==0
KE=s.integrate(s.integrate(s.expand(rho/2*(ur**2+ut**2)*2*s.pi*r**2*s.sin(t)),(r,a,s.oo)),(t,0,s.pi))
print('u_r',ur,'u_theta',ut,'KE',s.simplify(KE)); assert s.simplify(KE-s.pi*rho*a**3*U**2/3)==0
# independent route: force on the sphere from unsteady Bernoulli
Ugrad=U*(s.cos(t)*ur-s.sin(t)*ut)
phit=-V*a**3*s.cos(t)/(2*r**2)-Ugrad
P=(-rho*(phit+(ur**2+ut**2)/2)).subs(r,a)
F=s.simplify(s.integrate(s.expand(-P*s.cos(t)*2*s.pi*a**2*s.sin(t)),(t,0,s.pi)))
print('hydrodynamic force along U',F)
vol=s.Rational(4,3)*s.pi*a**3
sol=s.solve(rs*vol*V-(rs-rho)*vol*g-F,V)[0]
print('dU/dt',s.simplify(sol)); assert s.simplify(sol-(rs-rho)*g/(rs+rho/2))==0
print('PASS')
