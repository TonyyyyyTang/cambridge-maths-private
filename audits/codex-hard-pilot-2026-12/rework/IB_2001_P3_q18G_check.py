"""Lab-frame potential with moving centre X(t): Laplace, boundary condition, Euler equation, surface force."""
import sympy as sp
x,y,t,a,rho,pinf=sp.symbols('x y t a rho p_inf',real=True); th=sp.symbols('theta',real=True)
X=sp.Function('X')(t); U=X.diff(t); s=x-X; r2=s**2+y**2
phi=-U*a**2*s/r2
assert sp.simplify(sp.diff(phi,x,2)+sp.diff(phi,y,2))==0
u,v=sp.diff(phi,x),sp.diff(phi,y)
R=sp.symbols('R',positive=True)
pol=lambda e: e.subs(y,R*sp.sin(th)).subs(x,X+R*sp.cos(th))
bc=sp.simplify((pol(u)*sp.cos(th)+pol(v)*sp.sin(th)-U*sp.cos(th)).subs(R,a)); assert bc==0
# claimed pressure, written in Cartesians: cos th/r=s/r2, cos2th/r^2=(s^2-y^2)/r2^2
p=pinf+rho*(a**2*U.diff(t)*s/r2+U**2*a**2*(s**2-y**2)/r2**2-U**2*a**4/(2*r2**2))
D=lambda w: sp.diff(w,t)+u*sp.diff(w,x)+v*sp.diff(w,y)
assert sp.simplify(rho*D(u)+sp.diff(p,x))==0 and sp.simplify(rho*D(v)+sp.diff(p,y))==0
r_=sp.symbols('r_',positive=True)
pr=pinf+rho*(a**2*U.diff(t)*sp.cos(th)/r_+U**2*a**2*sp.cos(2*th)/r_**2-U**2*a**4/(2*r_**4))
A=sp.symbols('A',positive=True); ps=pr.subs(r_,A).subs(a,A)
Fx=sp.simplify(sp.integrate(sp.expand(-ps*sp.cos(th)*A),(th,0,2*sp.pi))); Fy=sp.simplify(sp.integrate(sp.expand(-ps*sp.sin(th)*A),(th,0,2*sp.pi)))
assert sp.simplify(Fx+sp.pi*rho*A**2*U.diff(t))==0 and Fy==0
print("Laplace, normal velocity, full Euler equation OK; F_parallel =",Fx,"; F_perp =",Fy)
