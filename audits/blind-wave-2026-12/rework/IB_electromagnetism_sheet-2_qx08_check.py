import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
t,X,Y,L,R,m,z=sp.symbols('t X Y L R m z',positive=True); x=sp.Function('x')(t); B=sp.Function('B')(t)
ez=sp.Matrix([0,0,1])
# emf from line integral of (E + v x B).dl, E one solution of curl E=-dB/dt (plus arbitrary gradient)
a,b=sp.symbols('a b')
E=sp.Matrix([a*sp.diff(B,t)*Y, (a-1)*sp.diff(B,t)*X, 0])
assert sp.simplify(sp.diff(E[1],X)-sp.diff(E[0],Y)+sp.diff(B,t))==0
v=sp.Matrix([sp.diff(x,t),0,0]); vB=v.cross(B*ez)
emf=(sp.integrate(E[0].subs(Y,0),(X,0,x))+sp.integrate((E[1]+vB[1]).subs(X,x),(Y,0,L))
     -sp.integrate(E[0].subs(Y,L),(X,0,x))-sp.integrate(E[1].subs(X,0),(Y,0,L)))
assert sp.simplify(emf+L*sp.diff(B*x,t))==0
I=emf/R; F=(I*L*sp.Matrix([0,1,0])).cross(B*ez)
assert sp.simplify(F[0]+B*L**2/R*sp.diff(B*x,t))==0 and F[1]==0==F[2]
print('emf, current, force: OK')
B0,x0,v0=sp.symbols('B0 x0 v0',positive=True); k=B0**2*L**2/(m*R)
s=x0+v0/k*(1-sp.exp(-k*t))
assert sp.simplify(m*sp.diff(s,t,2)+B0**2*L**2/R*sp.diff(s,t))==0
assert sp.simplify(s.subs(t,0)-x0)==0 and sp.simplify(sp.diff(s,t).subs(t,0)-v0)==0
assert sp.simplify(sp.limit(s.subs({B0:1,L:1,m:2,R:3}),t,sp.oo)-(x0+6*v0))==0
heat=sp.integrate(sp.simplify((B0*L*sp.diff(s,t))**2/R),(t,0,sp.oo)); assert sp.simplify(heat-m*v0**2/2)==0
print('constant-B solution, limit, energy: OK')
# numerical, switch-on jump: v just after = v0- - L^2 x0 B0^2/(2mR)
def run(T):
    b=lambda u:1.3*min(u/T,1); db=lambda u:1.3/T if u<T else 0
    f=lambda u,y:[y[1],-b(u)*(db(u)*y[0]+b(u)*y[1])*.49/(2*.6)]
    return solve_ivp(f,(0,T),[1,.8],rtol=1e-10,atol=1e-12).y[1,-1]
print('switch-on velocity',run(1e-5),.8-.49*1.69/(2*2*.6))
assert abs(run(1e-5)-(.8-.49*1.69/2.4))<1e-4
