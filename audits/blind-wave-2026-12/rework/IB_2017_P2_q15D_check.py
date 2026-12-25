import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks
t,m,k,h=sp.symbols('t m k h',positive=True)
R,P=sp.Function('r')(t),sp.Function('phi')(t)
L=m*R.diff(t)**2/2+m*R**2*P.diff(t)**2/2-k*m*R**2
def EL(q): return sp.simplify(L.diff(q.diff(t)).diff(t)-L.diff(q))
assert sp.simplify(EL(R)-(m*R.diff(t,2)-m*R*P.diff(t)**2+2*k*m*R))==0
assert sp.simplify(EL(P)-(m*R**2*P.diff(t)).diff(t))==0
r,pr,pp,rd,pd=sp.symbols('r p_r p_phi rd pd',positive=True)
L0=m*rd**2/2+m*r**2*pd**2/2-k*m*r**2
s=sp.solve([L0.diff(rd)-pr,L0.diff(pd)-pp],[rd,pd],dict=True)[0]
H=sp.expand((pr*rd+pp*pd-L0).subs(s))
assert sp.simplify(H-(pr**2/2/m+pp**2/(2*m*r**2)+k*m*r**2))==0
V=m*(h**2/(2*m**2*r**2)+k*r**2)
assert sp.simplify(-H.diff(r).subs(pp,h)+V.diff(r))==0
r0=(h**2/(2*m**2*k))**sp.Rational(1,4)
assert sp.simplify(V.diff(r).subs(r,r0))==0
assert sp.simplify(V.diff(r,2).subs(r,r0)-8*k*m)==0
print('EL, H, V_eff, r0, V_eff\'\'(r0)=8km: ok')
# Cartesian motion x''=-2k x compared with Hamilton's equations; conserved quantities
M,K=1.7,0.6
f=lambda t,y:[y[2]/M,y[3]/(M*y[0]**2),y[3]**2/(M*y[0]**3)-2*K*M*y[0],0]
y0=[1.1,0.3,0.4,2.0]
T=np.linspace(0,12,400); S=solve_ivp(f,(0,12),y0,t_eval=T,rtol=1e-11,atol=1e-12).y
c,sn=np.cos(.3),np.sin(.3); vr,vt=y0[2]/M,y0[3]/(M*1.1); w=np.sqrt(2*K)
X0=1.1*np.array([c,sn]); V0=vr*np.array([c,sn])+vt*np.array([-sn,c])
X=np.outer(np.cos(w*T),X0)+np.outer(np.sin(w*T)/w,V0)
print('max |polar-Cartesian|',np.abs(np.c_[S[0]*np.cos(S[1]),S[0]*np.sin(S[1])]-X).max())
E=S[2]**2/2/M+S[3]**2/(2*M*S[0]**2)+K*M*S[0]**2; print('energy drift',np.ptp(E))
# small perturbation of circular orbit: frequency sqrt(8k)
rr=(4.0/(2*M*M*K))**.25
T=np.linspace(0,40,40001); S=solve_ivp(f,(0,40),[rr*1.01,0,0,2.0],t_eval=T,rtol=1e-11,atol=1e-12).y
pk=T[find_peaks(S[0])[0]]; print('radial freq',2*np.pi/np.diff(pk).mean(),'sqrt(8k)',np.sqrt(8*K),'range r/r0',S[0].min()/rr,S[0].max()/rr)
