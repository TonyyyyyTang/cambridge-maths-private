import numpy as np, sympy as sp
from scipy.integrate import dblquad, quad
r,k=sp.symbols('r k',positive=True); U=sp.Function('U')
g=-U(r)/(4*sp.pi*r); L=sp.diff(r**2*sp.diff(g,r),r)/r**2+k**2*g
assert sp.simplify(-4*sp.pi*r*L-(U(r).diff(r,2)+k**2*U(r)))==0
gs=-sp.exp(sp.I*k*r)/(4*sp.pi*r); assert sp.limit(4*sp.pi*r**2*sp.diff(gs,r),r,0)==1; print("(ii) radial ODE and unit flux OK")
X=sp.symbols('x y z',real=True); P=sp.symbols('xp yp zp',real=True)
d=lambda s: sp.sqrt((X[0]-P[0])**2+(X[1]-P[1])**2+(X[2]-s*P[2])**2)
gN=-sum(sp.exp(sp.I*k*d(s))/(4*sp.pi*d(s)) for s in (1,-1))
assert sp.simplify(sp.diff(gN,P[2]).subs(P[2],0))==0
H=sum(sp.diff(gN,p,2) for p in P)+k**2*gN
assert abs(complex(H.subs(dict(zip(X+P,(.3,-.4,.9,1.1,.2,.5)))).subs(k,1.7).evalf(30)))<1e-15; print("(iii) dg/dz'=0 on z'=0; Helmholtz OK")
K,a,A=1.7,1.0,1.3
def psi(rho,z):
    n=120; t,w=np.polynomial.legendre.leggauss(n); s=(t+1)*a/2; ph=2*np.pi*np.arange(400)/400
    S,PH=np.meshgrid(s,ph,indexing='ij'); D=np.sqrt(rho**2+S**2-2*rho*S*np.cos(PH)+z*z)
    return -A/(2*np.pi)*np.sum(w[:,None]*a/2*S*np.exp(1j*K*D)/D)*2*np.pi/400
z=.6; ex=1j*A/K*(np.exp(1j*K*np.hypot(a,z))-np.exp(1j*K*z)); print("axis:",psi(0,z),ex); assert abs(psi(0,z)-ex)<1e-10
h=1e-2; p=(.7,.5)
# 4th order differences for psi_rr+psi_r/r+psi_zz+k^2 psi
c2=np.array([-1,16,-30,16,-1])/12/h**2; c1=np.array([1,-8,0,8,-1])/12/h; J=range(-2,3)
fr=np.array([psi(p[0]+j*h,p[1]) for j in J]); fz=np.array([psi(p[0],p[1]+j*h) for j in J])
res=c2@fr+c1@fr/p[0]+c2@fz+K*K*fr[2]; print("(iv) Helmholtz residual",abs(res)); assert abs(res)<1e-4
def dz(rho,z):  # derivative by differentiating the kernel; polar coords about the field point
    f=lambda ph,s:(1-1j*K*np.hypot(s,z))*np.exp(1j*K*np.hypot(s,z))*s/np.hypot(s,z)**3
    def frac(s): # fraction of the circle radius s about the field point lying inside the disc
        if rho==0: return float(s<a)
        c=(a*a-rho*rho-s*s)/(2*rho*s); return 1-np.arccos(np.clip(c,-1,1))/np.pi if False else np.arccos(np.clip(-c,-1,1))/np.pi
    pts=sorted({abs(a-rho),a+rho}); out=0; lo=0
    for hi in pts:
        q=np.geomspace(max(lo,1e-9),hi,30) if lo==0 else [lo,hi]
        q=[0,*q] if lo==0 else q
        for u,v in zip(q[:-1],q[1:]):
            for part,u1 in ((np.real,1),(np.imag,1j)): out+=u1*quad(lambda s:part(f(0,s))*frac(s),u,v,limit=200)[0]
        lo=hi
    return A*z*out
fd=(psi(.5,.5+h)-psi(.5,.5-h))/2/h; print("kernel derivative vs FD:",dz(.5,.5),fd); assert abs(dz(.5,.5)-fd)<1e-3
for rho,t in ((0,A),(.5,A),(1.5,0),(3,0)):
    v=dz(rho,1e-4); print("psi_z at rho=",rho,"z=1e-4:",v,"target",t); assert abs(v-t)<2e-3
s=np.array([psi(R*.6,R*.8) *R for R in (20,40,80)]); print("|r psi|:",abs(s)); assert abs(s).max()<A*a*a/2*1.1
print("ALL OK")
