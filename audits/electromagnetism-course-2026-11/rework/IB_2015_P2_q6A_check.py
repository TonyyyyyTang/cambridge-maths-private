"""Blind-audit check for IB/2015/P2/q6A: relativistic motion in a constant electric field."""
import sympy as sp
t,m,c,q,E=sp.symbols('t m c q E',positive=True)
s=sp.sqrt(1+(q*E*t/(m*c))**2)
v=q*E*t/m/s; x=m*c**2/(q*E)*(s-1)
gam=1/sp.sqrt(1-v**2/c**2)
assert sp.simplify(gam-s)==0
assert sp.simplify(sp.diff(m*s*v,t)-q*E)==0           # d(gamma m v)/dt = qE
assert v.subs(t,0)==0 and x.subs(t,0)==0
assert sp.simplify(sp.diff(x,t)-v)==0
assert sp.simplify(m*c**2*(s-1)-q*E*x)==0             # energy: KE = qEx
assert sp.simplify(sp.limit(v,t,sp.oo)-c)==0
assert sp.simplify(sp.diff(v,t)-q*E/m/s**3)==0
assert sp.simplify(sp.series(x,t,0,6).removeO()-(q*E*t**2/(2*m)-q**3*E**3*t**4/(8*m**3*c**2)))==0
# independent numerics: RK4 on dv/dt=(qE/m)(1-v^2/c^2)^{3/2}, m=1.3,c=2,q=.7,E=-1.9 (E negative)
M,CC,QQ,EE=1.3,2.0,.7,-1.9
acc=lambda u:QQ*EE/M*(1-u*u/CC**2)**1.5
N=20000;h=5.0/N;u=p=0.0
for _ in range(N):
    k1=acc(u);k2=acc(u+h*k1/2);k3=acc(u+h*k2/2);k4=acc(u+h*k3)
    p+=h*(u+h*(k1+k2+k3)/6);u+=h*(k1+2*k2+2*k3+k4)/6
r=(1+(QQ*EE*5/(M*CC))**2)**.5
assert abs(u-QQ*EE*5/M/r)<1e-9 and abs(p-M*CC**2/(QQ*EE)*(r-1))<1e-9
assert abs(abs(p)-M*CC**2/(QQ*abs(EE))*(r-1))<1e-9
print("PASS IB/2015/P2/q6A: velocity, limit c, distance, non-relativistic limit, energy, RK4")
