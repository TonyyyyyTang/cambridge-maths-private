"""Moving bar: integrate the dynamics directly (EMF by quadrature of v x B and by flux rule), compare with formulae."""
import numpy as np
from scipy.integrate import solve_ivp, quad
m,R,L=0.7,1.3,0.9
def emf_motional(v,B):  # integral of (v x B).dl along bar E->F (dl = +y)
    return quad(lambda y: np.cross([v,0,0],[0,0,B])[1],0,L)[0]
def force(I,B):         # integral I dl x B
    return quad(lambda y: I*np.cross([0,1,0],[0,0,B])[0],0,L)[0]
for B,E0,v0,s0 in [(1.1,2.0,0.5,0.3),(1.1,0.4,3.0,0.3),(-0.8,-1.0,2.0,0.5),(1.1,0.0,2.0,0.4)]:
    def rhs(t,y):
        I=(E0+emf_motional(y[1],B))/R
        return [y[1],force(I,B)/m,I*I*R,E0*I]
    sol=solve_ivp(rhs,(0,6),[s0,v0,0,0],rtol=1e-10,atol=1e-12)
    t=6;tau=m*R/(B*L)**2;vi=E0/(B*L)
    s=s0+vi*t+(v0-vi)*tau*(1-np.exp(-t/tau));v=vi+(v0-vi)*np.exp(-t/tau)
    y=sol.y[:,-1]
    assert abs(y[0]-s)<1e-7 and abs(y[1]-v)<1e-7
    assert abs(emf_motional(1.7,B)+B*L*1.7)<1e-12   # equals -d(BLs)/dt
    assert abs(0.5*m*v0**2+y[3]-y[2]-0.5*m*y[1]**2)<1e-7
    print("B,E0=",B,E0,": s,v agree with formula; KE0 + battery work = KE + heat, residual",0.5*m*v0**2+y[3]-y[2]-0.5*m*y[1]**2)
    if E0==0:
        T=40*tau; sol=solve_ivp(rhs,(0,T),[s0,v0,0,0],rtol=1e-10,atol=1e-12)
        print("E0=0: heat",sol.y[2,-1],"  m v0^2/2 =",0.5*m*v0**2,"  distance",sol.y[0,-1]-s0,"  m R v0/(BL)^2 =",tau*v0)
        assert abs(sol.y[2,-1]-0.5*m*v0**2)<1e-7
# (v) with self-inductance Lam(s): energy law
B,v0=1.1,2.0; Lam=lambda s:0.05+0.1*s; dL=0.1
def rhs(t,y):
    s,v,I,Q=y
    return [v,(B*L*I+0.5*I*I*dL)/m,(-I*R-B*L*v-dL*v*I)/Lam(s),I*I*R]
sol=solve_ivp(rhs,(0,12),[0.4,v0,0,0],rtol=1e-10,atol=1e-12,dense_output=True)
s,v,I,Q=sol.y
print("(v) KE+field+heat drift:",np.ptp(0.5*m*v**2+0.5*Lam(s)*I**2+Q)); assert np.ptp(0.5*m*v**2+0.5*Lam(s)*I**2+Q)<1e-7
