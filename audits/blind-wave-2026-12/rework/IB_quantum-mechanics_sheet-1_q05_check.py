"""Numerical tests of the quantitative claims made in the discussion."""
import numpy as np
from scipy.constants import h, hbar, m_e, c, e
# 1. de Broglie wavelength and fringe spacing for illustrative numbers
E=50e3*e; p=np.sqrt(E*(E+2*m_e*c**2))/c; lam=h/p
print("50 keV wavelength (pm): %.3f, fringe spacing for d=1um, L=1m (um): %.3f"%(lam*1e12, lam/1e-6*1e6))
assert abs(lam*1e12-5.36)<0.01
# 2. exact path sum from two slits: spacing near the axis is lam L/d
d,L=1e-6,1.0
y=np.linspace(-20e-6,20e-6,400001)
diff=(d*y*2)/(np.hypot(L,y+d/2)+np.hypot(L,y-d/2))   # r1-r2 exactly, no cancellation
I=np.abs(1+np.exp(2j*np.pi*diff/lam))**2
pk=y[1:-1][(I[1:-1]>I[:-2])&(I[1:-1]>=I[2:])]
print("measured spacing/ (lam L/d) =",np.diff(pk).mean()/(lam*L/d))
assert np.allclose(np.diff(pk),lam*L/d,rtol=2e-3)
# 3. Opening a second slit lowers the rate at some points (excluded for particles, P12=P1+P2)
print("min I12 =",I.min()," with I1 = 1");  assert I.min()<1e-6
# 4. which-way marking with overlap s: visibility = |s|
for s in (1,.5,0):
    J=2+2*s*np.cos(2*np.pi*diff/lam); V=(J.max()-J.min())/(J.max()+J.min()); assert abs(V-s)<1e-6
# 5. free electron packet, initial width 1 Angstrom, after 1 s
s0=1e-10; print("width after 1 s (km):",s0*np.sqrt(1+(hbar/(2*m_e*s0**2))**2)/1e3)
# 6. pilot-wave model: trajectories dx/dt = Im(psi'/psi) reproduce |psi_t|^2 with fringes (hbar=m=1)
a,s=3.,.5
def amp(x,t):
    q=1+1j*t/(2*s*s); g=lambda u:np.exp(-u*u/(4*s*s*q))/np.sqrt(q)
    A,B=g(x-a),g(x+a); return A+B, (-(x-a)*A-(x+a)*B)/(2*s*s*q)
v=lambda x,t:(lambda f:(f[1]/f[0]).imag)(amp(x,t))
rng=np.random.default_rng(1); N=20000
x=np.where(rng.random(N)<.5,a,-a)+s*rng.normal(size=N); side=np.sign(x)
T,M=4.,4000; dt=T/M
for k in range(M):
    t=k*dt; k1=v(x,t);k2=v(x+dt*k1/2,t+dt/2);k3=v(x+dt*k2/2,t+dt/2);k4=v(x+dt*k3,t+dt); x=x+dt*(k1+2*k2+2*k3+k4)/6
g=np.linspace(-60,60,240001); P=np.abs(amp(g,T)[0])**2; F=np.cumsum(P);F/=F[-1]
u=np.interp(np.sort(x),g,F); ks=np.abs(u-(np.arange(N)+.5)/N).max()
print("pilot wave: KS distance to |psi|^2 = %.4f (5%% level %.4f); fraction crossing axis = %g"%(ks,1.36/np.sqrt(N),np.mean(np.sign(x)!=side)))
assert ks<1.63/np.sqrt(N) and np.all(np.sign(x)==side)
near=np.histogram(x,bins=np.array([-.25,.25])+0)[0][0]; z=np.pi*T/(2*a)
dark=np.histogram(x,bins=[z-.25,z+.25])[0][0]; print("hits in equal windows: bright",near,"dark",dark); assert dark<.2*near
print("ALL OK")
