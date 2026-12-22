"""Blind-audit check, IB/2005/P2/q17H. s=+1: anticlockwise seen from above; s=-1: clockwise seen from above."""
import sympy as sp
X=sp.symbols('x y Z',real=True); b=sp.symbols('b',real=True,nonzero=True)
a,m,R,g,L=sp.symbols('a m R g L',positive=True); z,t,I,rho,zd,u=sp.symbols('z t I rho zd u',real=True)
Bf=lambda p: b*(sp.Matrix(p)-3*sp.Matrix([0,0,1])*p[2])
B=Bf(X); assert sum(sp.diff(B[i],X[i]) for i in range(3))==0
assert [sp.diff(B[k],X[j])-sp.diff(B[j],X[k]) for j,k in((1,2),(2,0),(0,1))]==[0,0,0]
flux_up=sp.integrate(Bf([rho*sp.cos(t),rho*sp.sin(t),z])[2]*rho,(rho,0,a),(t,0,2*sp.pi))
assert sp.simplify(flux_up+2*sp.pi*a**2*b*z)==0
p=sp.Matrix([a*sp.cos(t),a*sp.sin(t),z]); beta=2*sp.pi*a**2*b
eqs=[]
for s in(1,-1):
    F=(I*s*p.diff(t).cross(Bf(p))).applyfunc(lambda f:sp.integrate(sp.expand(f),(t,0,2*sp.pi)))
    assert sp.simplify(F-sp.Matrix([0,0,-s*beta*I]))==sp.zeros(3,1)
    cur=-sp.diff(s*flux_up,z)*zd/R               # I R = -d(flux)/dt for the matching normal
    eqs.append(sp.simplify(F[2].subs(I,cur)))
    v=m*g*R/(4*sp.pi**2*a**4*b**2)
    assert sp.simplify((-m*g+eqs[-1]).subs(zd,-v))==0
    Iv=sp.simplify(cur.subs(zd,-v)); assert sp.simplify(Iv**2*R-m*g*v)==0
    assert sp.simplify(Iv+s*m*g/beta)==0          # independent of R
assert sp.simplify(eqs[0]-eqs[1])==0 and sp.simplify(eqs[0]+beta**2*zd/R)==0
# general solution, height and velocity
T=sp.symbols('T',positive=True); w=-v+(u+v)*sp.exp(-g*T/v)
assert sp.simplify(m*sp.diff(w,T)+m*g+beta**2*w/R)==0 and w.subs(T,0)==u
assert sp.limit(v,R,0)==0
# R=0 with self-inductance L (current clockwise-from-above, zero current at rest at z0): SHM
z0=sp.symbols('z0',real=True); om=2*sp.pi*a**2*sp.Abs(b)/sp.sqrt(m*L)
zz=z0-g/om**2*(1-sp.cos(om*T)); cur=-beta*(zz-z0)/L
assert sp.simplify(m*sp.diff(zz,T,2)+m*g-beta*cur)==0
print("PASS IB/2005/P2/q17H: field equations, flux, force (both senses), terminal speed, energy, R->0")
