import sympy as sp, numpy as np
from scipy.integrate import quad, solve_ivp
x,y,z=sp.symbols('x y z',real=True); d,q,e,m,u,r=sp.symbols('d q epsilon m u r',positive=True)
phi=q/(4*sp.pi*e)*(1/sp.sqrt(x**2+y**2+(z-d)**2)-1/sp.sqrt(x**2+y**2+(z+d)**2))
E=[-sp.diff(phi,v) for v in (x,y,z)]
assert all(sp.simplify(c.subs(z,0))==0 for c in E[:2]) and sp.simplify(phi.subs(z,0))==0
sig=sp.simplify(e*E[2].subs(z,0)).subs(y,0).subs(x,r)
assert sp.simplify(sig+q*d/(2*sp.pi*(r**2+d**2)**sp.Rational(3,2)))==0
Q=sp.integrate(sig*2*sp.pi*r,(r,0,sp.oo)); print("induced charge",sp.simplify(Q)); assert sp.simplify(Q+q)==0
# force on q from the induced surface charge, q=eps=1
for D in (.5,1.,2.):
    F=quad(lambda R:-D/(2*np.pi*(R*R+D*D)**1.5)*2*np.pi*R*D/(4*np.pi*(R*R+D*D)**1.5),0,np.inf)[0]
    assert abs(F+1/(16*np.pi*D*D))<1e-9
print("force from surface charge = -q^2/(16 pi eps d^2)")
# equation of motion integrated numerically with q,eps,m,d all non-trivial
qn,en,mn,dn=1.7,.6,2.3,1.4; K=qn**2/(16*np.pi*en*mn)
ev=lambda t,w:w[0]-1e-4
ev.terminal=True
s=solve_ivp(lambda t,w:[w[1],-K/w[0]**2],(0,1e3),[dn,0],rtol=1e-11,atol=1e-13,events=ev,method='DOP853')
T=np.pi*dn**1.5*np.sqrt(2*np.pi*en*mn)/qn
print("ODE time",s.t_events[0][0],"formula",T); assert abs(s.t_events[0][0]-T)<1e-5
print("ALL PASS")
