"""Radial Euler equation for the pressure formula; linearisation; period of the full nonlinear ODE."""
import sympy as sp, math
r,t,rho,pinf,K=sp.symbols('r t rho p_inf K',positive=True); a=sp.Function('a',positive=True)(t)
b=sp.sqrt(a**2+K); S=a*a.diff(t); u=S/r
assert sp.simplify(b.diff(t)-u.subs(r,b))==0 and sp.simplify(u.subs(r,a)-a.diff(t))==0
p=pinf+rho*(S.diff(t)*sp.log(b/r)+S**2/2*(1/b**2-1/r**2))
assert sp.simplify(rho*(u.diff(t)+u*u.diff(r))+p.diff(r))==0 and sp.simplify(p.subs(r,b)-pinf)==0
pa=pinf+rho*((a*a.diff(t,2)+a.diff(t)**2)*sp.log(b/a)+a.diff(t)**2/2*(a**2/b**2-1))
assert sp.simplify(p.subs(r,a)-pa)==0
d,a0=sp.symbols('delta a0',positive=True); e=sp.Function('e')(t); B=sp.symbols('b0',positive=True)
sub=lambda E: E.subs(a,a0*(1+d*e)).doit().subs(K,B**2-a0**2)
l1=sp.simplify(sp.diff(sub(pa),d).subs(d,0).doit()); 
assert sp.simplify(l1-rho*a0**2*sp.log(B/a0)*e.diff(t,2))==0
assert sp.simplify(sp.diff(sub(b),d).subs(d,0)-a0**2/B*e)==0
print("b(t), radial Euler equation, p(a,t), both linearisations OK")
def period(eps,R=1.3,P=2.,A0=1.,B0=2.5):
    k=B0**2-A0**2
    def f(s):
        A,V=s; b2=A*A+k; lg=.5*math.log(b2/A/A)
        return V,((P*(A0/A)**2-P)/R-.5*V*V*(A*A/b2-1))/lg/A-V*V/A
    s=(A0*(1+eps),0.); h=1e-3; T=0; 
    while True:
        k1=f(s);k2=f((s[0]+h/2*k1[0],s[1]+h/2*k1[1]));k3=f((s[0]+h/2*k2[0],s[1]+h/2*k2[1]));k4=f((s[0]+h*k3[0],s[1]+h*k3[1]))
        n=tuple(s[i]+h/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]) for i in (0,1)); T+=h
        if s[1]<0<=n[1]: return 2*(T-h*n[1]/(n[1]-s[1]))   # half period
        s=n
w=math.sqrt(2*2./(1.3*math.log(2.5)))
for eps in (.05,.01,.002): print("eps=%g: nonlinear omega %.6f, formula %.6f"%(eps,2*math.pi/period(eps),w))
assert abs(2*math.pi/period(.002)/w-1)<1e-3   # half-period error is O(eps)
