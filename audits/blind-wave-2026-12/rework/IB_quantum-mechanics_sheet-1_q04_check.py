import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import quad
hb=1.054571817e-34; me=9.1093837e-31; mp=1.67262192e-27; q=1.602176634e-19; e0=8.8541878128e-12
K=q*q/(4*np.pi*e0); mm=207*me
a=lambda mu:hb**2/(mu*K)
red=lambda m1,m2:m1*m2/(m1+m2)
A0=a(me); ae=a(red(me,mp)); am=a(red(mm,mp))
print(f"a0={A0:.4e} m; fixed-proton muonic a={a(mm):.4e} m, ratio {A0/a(mm):.2f}")
print(f"reduced mass: e {ae:.4e} m, mu {am:.4e} m, ratio {ae/am:.2f}; E1(mu)={-K/(2*am)/q:.1f} eV")
# independent: numerical radial ground state u''/2mu + K u/r in units of A0, mean radius = 1.5 a
def ground(mu,Rm):
    N=20000; r=np.linspace(0,Rm,N+2)[1:-1]; d=r[1]-r[0]
    w,v=eigh_tridiagonal(1/(mu*d*d)-1/r,-np.ones(N-1)/(2*mu*d*d),select='i',select_range=(0,0))
    u=v[:,0]; return (r*u*u).sum()/(u*u).sum()/1.5, r[np.argmax(u*u)]
m1=red(1,mp/me); m2=red(207,mp/me)
g1,g2=ground(m1,30),ground(m2,30/186)
print("numerical <r>/1.5 and most probable r (units a0): e",g1,"mu",g2,"ratio",g1[0]/g2[0]); assert abs(g1[0]/g2[0]-ae/am)<.05
# WKB exponent 2G for tunnelling from separation R to 0
for name,M in(("p-p",mp/2),("d-t",1.2*mp)):
    for lab,R in(("ordinary H2, 0.74 A",0.74e-10),("muonic, 0.74 A/186",0.74e-10/186)):
        G=2*quad(lambda r:np.sqrt(2*M*K*(1/r-1/R))/hb,0,R)[0]; F=np.pi*np.sqrt(2*M*K*R)/hb
        assert abs(G-F)<1e-4*F
        print(f"{name} {lab}: 2G={G:.1f}, exp(-2G)=1e{-G/np.log(10):.0f}")
