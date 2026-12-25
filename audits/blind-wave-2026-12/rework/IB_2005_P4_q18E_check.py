import sympy as sp
x,z,t=sp.symbols('x z t',real=True)
k,g,r1,r2,w,h=sp.symbols('k g rho1 rho2 omega zeta0',positive=True)
A,B,W=sp.symbols('A B W')
E=sp.exp(sp.I*(k*x-w*t))
p1=A*sp.exp(-k*z)*E; p2=B*sp.exp(k*z)*E; ze=h*E
assert all(sp.simplify(sp.diff(p,x,2)+sp.diff(p,z,2))==0 for p in (p1,p2))
e1=sp.simplify((sp.diff(ze,t)-sp.diff(p1,z)).subs(z,0)/E)
e2=sp.simplify((sp.diff(ze,t)-sp.diff(p2,z)).subs(z,0)/E)
sol=sp.solve([e1,e2],[A,B],dict=True)[0]; print(sol)
e3=sp.simplify(((r1*(sp.diff(p1,t)+g*ze)-r2*(sp.diff(p2,t)+g*ze)).subs(z,0)/E).subs(sol))
res=sp.solve(sp.expand(e3).subs(w**2,W),W); print("omega^2 =",sp.factor(res[0]))
assert len(res)==1 and sp.simplify(res[0]-(r2-r1)/(r2+r1)*g*k)==0
# independent: small-amplitude energies (per unit x) with zeta=a cos kx: L = T(zeta_t)-V
# T = 1/4 (r1+r2) adot^2/k ; V = 1/4 (r2-r1) g a^2, computed by integration
a,ad=sp.symbols('a ad'); zz=sp.symbols('zz',real=True); K=2*sp.pi
kk=sp.Integer(1)
ph1=-ad*sp.exp(-zz)*sp.cos(x); ph2=ad*sp.exp(zz)*sp.cos(x)
q=lambda p:sp.expand(sp.diff(p,x)**2+sp.diff(p,zz)**2)
T=sp.integrate(sp.integrate(r1*q(ph1)/2,(x,0,K)),(zz,0,sp.oo))+sp.integrate(sp.integrate(r2*q(ph2)/2,(x,0,K)),(zz,-sp.oo,0))
V=sp.integrate((r2-r1)*g*(a*sp.cos(x))**2/2,(x,0,K))
w2=sp.simplify((V/a**2)/(T/ad**2)); print("energy method, k=1:",w2)
assert sp.simplify(w2-(r2-r1)*g/(r2+r1))==0
print("ALL OK")
