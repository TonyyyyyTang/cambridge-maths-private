import sympy as sp, random
t,R,s=sp.symbols('t R s',positive=True); rho,pinf=sp.symbols('rho p_inf',positive=True)
a=sp.Function('a',positive=True)(t); ad=a.diff(t); add=ad.diff(t)
u=a**2*ad/R**2
assert sp.simplify(sp.diff(R**2*u,R))==0 and sp.simplify(u.subs(R,a)-ad)==0
p=pinf+rho*((a**2*add+2*a*ad**2)/R-a**4*ad**2/(2*R**4))
# radial Euler equation directly, far field
assert sp.simplify(rho*(u.diff(t)+u*u.diff(R))+p.diff(R))==0
assert sp.limit(p.subs({add:s,ad:sp.Symbol('v')}).subs(a,sp.Symbol('A')),R,sp.oo)==pinf
print("continuity, kinematic condition, Euler equation, far field: OK")
# brute-force location/value of maximum vs claimed condition and formula
random.seed(1); inside=0
for _ in range(400):
    A=random.uniform(.3,3); v=random.uniform(-2,2); w=random.uniform(-3*2*v*v/A,2*v*v/A)
    f=lambda r:(A*A*w+2*A*v*v)/r-A**4*v*v/(2*r**4)
    cond=-2*v*v/A<w<0
    k=A*w+2*v*v
    grid=[A*(1+1e-6)*1.004**i for i in range(6000)]
    vals=[f(r) for r in grid]; i=max(range(len(grid)),key=vals.__getitem__)
    interior=0<i<len(grid)-1
    if abs(w)<.02*v*v/A or abs(k)<.02*v*v: continue
    assert interior==cond,(A,v,w,i)
    if cond:
        inside+=1
        Rm=A*(2*v*v/k)**(1/3); pm=.75*k**(4/3)/(2*v*v)**(1/3)
        assert abs(grid[i]/Rm-1)<.005 and abs(f(Rm)/pm-1)<1e-10 and vals[i]<=pm*(1+1e-12)
print("interior maximum iff -2 a'^2/a < a'' < 0; R_max, p_max OK on",inside,"interior cases")
C,B=sp.symbols('C B',positive=True); sol=(C*t+B)**sp.Rational(2,5)
ps=p.subs(R,a).subs(a,sol).doit()
assert sp.simplify(ps-pinf)==0
print("a=(Ct+B)^(2/5) gives p(a)=p_inf: OK")
