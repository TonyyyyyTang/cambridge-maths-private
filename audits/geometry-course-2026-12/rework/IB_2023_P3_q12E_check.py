"""Auditor's checks for IB/2023/P3/q12E (written blind)."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp

# 1. general identity: d/dt(sigma_u.g') - 1/2(E_u u'^2+2F_u u'v'+G_u v'^2) = sigma_u.g''
# (exact test on a concrete polynomial patch and curve; the general identity is proved by hand)
t,U,V=sp.symbols('t U V')
for W in (U,V):
    conc=[U**2*V+U+V**3, U*V**2-U**3+2*V, U**2+V**2+U*V]
    P=sp.Matrix(conc); Pu,Pv=P.diff(U),P.diff(V); PW=P.diff(W)
    uu,vv=t**2+1+t, t**3-2*t
    s2={U:uu,V:vv}; c=P.subs(s2); c1=c.diff(t); c2=c1.diff(t)
    e,f,g=Pu.dot(Pu),Pu.dot(Pv),Pv.dot(Pv)
    L=sp.diff(PW.subs(s2).dot(c1),t)-(e.diff(W).subs(s2)*uu.diff(t)**2+2*f.diff(W).subs(s2)*uu.diff(t)*vv.diff(t)+g.diff(W).subs(s2)*vv.diff(t)**2)/2-PW.subs(s2).dot(c2)
    assert sp.expand(L)==0
print("geodesic-equation identity (both components): ok")

# 2. hyperboloid: curvature, examples
z,ph=sp.symbols('z phi',real=True); r=sp.sqrt(z**2+1)
s=sp.Matrix([r*sp.cos(ph),r*sp.sin(ph),z]); a,b=s.diff(z),s.diff(ph); n=a.cross(b)
e,f,g=a.dot(a),a.dot(b),b.dot(b)
K=sp.simplify((s.diff(z,2).dot(n)*s.diff(ph,2).dot(n)-s.diff(z,ph).dot(n)**2)/n.dot(n)/(e*g-f**2))
assert sp.simplify(K+1/(1+2*z**2)**2)==0
print("K =",sp.factor(K))
N=sp.Matrix([sp.sqrt(2)*sp.cos(t),sp.sqrt(2)*sp.sin(t),-1])
c=sp.Matrix([sp.sqrt(2)*sp.cos(t),sp.sqrt(2)*sp.sin(t),1]); cr=c.diff(t,2).cross(N)
assert sp.simplify(cr.dot(cr))==2; print("(i) parallel z=1: |gamma'' x N|^2 = 2, not a geodesic")
x,y=sp.symbols('x y')
assert sp.factor((x**2+y**2-z**2-1).subs(x,1))==(y-z)*(y+z); print("(iii) x=1 gives (y-z)(y+z)=0; directions (0,1,1).(0,1,-1) =",sp.Matrix([0,1,1]).dot(sp.Matrix([0,1,-1])))

# 3. geodesic from (sqrt2,0,1) tangent to parallel stays at z>=1
def rhs(t,Y):
    p,w=Y[:3],Y[3:]; m=np.array([p[0],p[1],-p[2]]); lam=-(w[0]**2+w[1]**2-w[2]**2)/m.dot(m)
    return np.r_[w,lam*m]
for sg in (1,-1):
    q=solve_ivp(rhs,(0,40*sg),[2**.5,0,1,0,1,0],rtol=1e-11,atol=1e-12)
    X=q.y; assert X[2].min()>1-1e-8
    cl=X[0]*X[4]-X[1]*X[3]; assert abs(cl-2**.5).max()<1e-6
    print("min z =",X[2].min()," end z =",X[2,-1]," Clairaut drift =",abs(cl-2**.5).max())
print("all checks passed")
