"""ODE solution, sign, and a direct simulation of the adjustment problem (g=f=H=1)."""
import sympy as sp, numpy as np
x=sp.symbols('x',real=True)
L=sp.exp(2*x)/3-2*sp.exp(x)/3; R=sp.exp(-2*x)/3-2*sp.exp(-x)/3
assert sp.simplify(sp.diff(L,x,2)-L-sp.exp(2*x))==0 and sp.simplify(sp.diff(R,x,2)-R-sp.exp(-2*x))==0
assert L.subs(x,0)==R.subs(x,0)==sp.Rational(-1,3); assert sp.diff(L,x).subs(x,0)==sp.diff(R,x).subs(x,0)==0
xs=np.linspace(-15,15,3001); e=np.exp(-abs(xs)); assert ((e*e-2*e)/3<0).all()
print("requested solution eta=(e^{-2|x|}-2e^{-|x|})/3: ODE, matching, sign OK; integral =",sp.integrate(L,(x,-sp.oo,0))+sp.integrate(R,(x,0,sp.oo)))
# simulation: staggered grid, eta at half nodes, u,v at nodes; trapezoidal-free leapfrog-type splitting via RK4
W=150.; dx=0.1; n=int(2*W/dx); xn=-W+dx*np.arange(n+1); xh=xn[:-1]+dx/2
v=-0.5*np.sign(xn)*np.exp(-2*abs(xn)); u=0*xn; h=0*xh
q0=np.diff(v)/dx-h
def rhs(u,v,h):
    ux=np.zeros_like(u); ux[1:-1]=v[1:-1]-np.diff(h)/dx
    return ux,-u,-np.diff(u)/dx
dt=0.05; T=130.; avg=0*h; w=0; av=0*v
for k in range(int(T/dt)):
    s=(u,v,h); k1=rhs(*s); k2=rhs(*[a+dt/2*b for a,b in zip(s,k1)]); k3=rhs(*[a+dt/2*b for a,b in zip(s,k2)]); k4=rhs(*[a+dt*b for a,b in zip(s,k3)])
    u,v,h=[a+dt/6*(p+2*q+2*r+t) for a,p,q,r,t in zip(s,k1,k2,k3,k4)]
    t=(k+1)*dt
    if t>30:
        c=np.sin(np.pi*(t-30)/(T-30))**2; avg+=c*h; av+=c*v; w+=c
avg/=w; av/=w
assert abs(np.diff(v)/dx-h-q0).max()<1e-10
m=abs(xh)<6; E=np.exp(-abs(xh))
asked=(E**2-2*E)/3; sheet=E**2/3-E/6
print("PV conserved in simulation; late-time mean vs requested solution, max diff %.4f; vs solution keeping the sheet -(g/f)delta(x), max diff %.4f"%(abs(avg-asked)[m].max(),abs(avg-sheet)[m].max()))
i=np.argmin(abs(xn)); print("late mean v just left/right of 0: %.3f %.3f"%(av[i-1],av[i+1]))
assert abs(avg-sheet)[m].max()<0.01
