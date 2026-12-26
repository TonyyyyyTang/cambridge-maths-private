import numpy as np, sympy as sp
from scipy.optimize import brentq
z,g,U0,A0,rho,M,al=sp.symbols('z g U0 A0 rho M alpha',positive=True)
U=U0*sp.sqrt(1-2*g*z/U0**2);A=A0/sp.sqrt(1-2*g*z/U0**2)
print('Bernoulli,mass',sp.simplify(U**2/2+g*z-U0**2/2)==0,sp.simplify(U*A-U0*A0)==0)
# momentum balance on a thin jet slice (independent of Bernoulli): d(rho A U^2)/dz = -rho g A
print('slice momentum',sp.simplify(sp.diff(rho*A*U**2,z)+rho*g*A)==0)
print('leading order',sp.series(U/U0,g,0,2),sp.series(A/A0,g,0,2))
# (ii) numerically integrate momentum flux over a conical annular outlet of small thickness
alp,Un,An,r=0.7,3.0,0.02,1.1
s0=50.;d=np.roots([np.pi*np.cos(alp),2*np.pi*s0*np.sin(alp),-An]);d=d[d>0].min()  # normal thickness: annulus area = A
xs=(np.arange(2000)+.5)*d/2000; out=np.sum(2*np.pi*(s0*np.sin(alp)+xs*np.cos(alp)))*d/2000
print('outlet area',out,An,'force',r*An*Un**2-r*out*Un*Un*np.cos(alp),r*An*Un**2*(1-np.cos(alp)))
# (iii) solve force balance numerically and compare with closed form
G,u,a,Mn=9.8,12.,1e-3,None
F=lambda h:r*1000*(a/np.sqrt(1-2*G*h/u**2))*(u*u-2*G*h)*(1-np.cos(alp))
Mn=.97*F(0)/G; hn=brentq(lambda h:F(h)-Mn*G,0,.99*u*u/2/G)
print('h',hn,u*u/2/G*(1-(Mn*G/(r*1000*a*u*u*(1-np.cos(alp))))**2),'2gh/U0^2',2*G*hn/u**2)
