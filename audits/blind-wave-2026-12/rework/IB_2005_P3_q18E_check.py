import sympy as sp
r,th=sp.symbols('r theta',positive=True);U,a,k,rho,P=sp.symbols('U a kappa rho p_inf',positive=True)
phi=U*(r+a**2/r)*sp.cos(th)+k*th/(2*sp.pi)
ur=sp.diff(phi,r);ut=sp.diff(phi,th)/r
assert sp.simplify(sp.diff(r*ur,r)/r+sp.diff(ut,th)/r)==0
assert sp.simplify(sp.diff(r*ut,r)-sp.diff(ur,th))==0
assert sp.simplify(ur.subs(r,a))==0
assert sp.simplify(sp.integrate(ut*r,(th,0,2*sp.pi)))==k
ux=ur*sp.cos(th)-ut*sp.sin(th);uy=ur*sp.sin(th)+ut*sp.cos(th)
assert sp.simplify(sp.limit(ux,r,sp.oo)-U)==0 and sp.simplify(sp.limit(uy,r,sp.oo))==0
p=P+rho/2*(U**2-ur**2-ut**2); ps=p.subs(r,a)
assert sp.simplify(ps-(P+rho*U**2/2-rho/2*(2*U*sp.sin(th)-k/(2*sp.pi*a))**2))==0
# steady Euler, x-component, checked symbolically
dx=lambda f:sp.cos(th)*sp.diff(f,r)-sp.sin(th)/r*sp.diff(f,th)
dy=lambda f:sp.sin(th)*sp.diff(f,r)+sp.cos(th)/r*sp.diff(f,th)
assert sp.simplify(rho*(ux*dx(ux)+uy*dy(ux))+dx(p))==0 and sp.simplify(rho*(ux*dx(uy)+uy*dy(uy))+dy(p))==0
I=[sp.simplify(sp.integrate(sp.expand(ps*q*a),(th,0,2*sp.pi))) for q in(sp.cos(th),sp.sin(th))]
print("printed integral:",I)
# independent: control-volume momentum balance at radius R gives force on cylinder
R=sp.symbols('R',positive=True)
F=[]
for q,u in((sp.cos(th),ux),(sp.sin(th),uy)):
    e=sp.expand(sp.expand(-(p*q+rho*u*ur)).subs(r,R)*R)
    F.append(sp.simplify(sp.integrate(sp.expand(sp.expand_trig(e)),(th,0,2*sp.pi))))
print("force on cylinder by momentum balance:",F)
assert I==[0,rho*U*k] and F==[0,-rho*U*k]
print("OK")
