import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
m,c=sp.symbols('m c',positive=True);u=sp.symbols('u1:4',real=True);x=sp.symbols('x1:4',real=True);l=sp.symbols('l',positive=True)
V=sp.Function('V')(*x);r=sp.sqrt(sum(a*a for a in u));L=m*c*r-V
p=sp.Matrix([L.diff(a) for a in u])
assert sp.simplify(p.dot(p)-m**2*c**2)==0
assert sp.simplify(p.dot(sp.Matrix(u))-L-V)==0
W=sp.hessian(L,u); assert sp.simplify(W*sp.Matrix(u))==sp.zeros(3,1) and sp.simplify(W.det())==0
# elimination of p and the multiplier from p.u - V - l(p^2-m^2c^2)/2 returns L
P=sp.Matrix(u)/l; ext=P.dot(sp.Matrix(u))-V-l*(P.dot(P)-m**2*c**2)/2
assert sp.simplify(ext.diff(l).subs(l,r/(m*c)))==0 and sp.simplify(ext.subs(l,r/(m*c))-L)==0
# explicit motion: V=k(x^2+y^2)/2, circle of radius R with constant speed: d/dt(p) = -grad V fixes |xdot|
t=sp.symbols('t',real=True);R,k,w=sp.symbols('R k w',positive=True)
X=sp.Matrix([R*sp.cos(w*t),R*sp.sin(w*t),0]);pd=(m*c*X.diff(t)/(R*w)).diff(t)
sol=sp.solve(sp.simplify((pd+k*X)[0]).subs(t,0),w);print("omega =",sol);assert sol==[R*k/(c*m)]
assert sp.simplify((pd+k*X).subs(w,sol[0]))==sp.zeros(3,1)
print("all checks passed")
