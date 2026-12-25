import mpmath as mp, numpy as np
t=np.arange(4096)*2*np.pi/4096
J=lambda f,R:np.log(np.abs(f(R*np.exp(1j*t)))).mean()
# |psi|=1 on the circle
w,R=.7-1.1j,2.; z=R*np.exp(1j*t); assert np.allclose(abs(R*(z-w)/(R*R-np.conj(w)*z)),1)
# zero-free F, F(0)=1
assert abs(J(lambda z:np.exp(np.sin(z)+z**2),2.))<1e-10
# Jensen with F(0)!=0, a double zero, and zeros outside
zs=[.5+.5j,.5+.5j,-1.2,1.9j,3.1]; f=lambda z:np.exp(z)*(2-1j)*np.prod([z-a for a in zs],axis=0)
rhs=np.log(abs(f(np.array(0j))))+sum(np.log(2/abs(a)) for a in zs if abs(a)<2)
print("Jensen:",J(f,2.),rhs); assert abs(J(f,2.)-rhs)<1e-9
# F(0)=0 version
g=lambda z:z**3*f(z); assert abs(J(g,2.)-(3*np.log(2)+rhs))<1e-9
# zero ON the circle: additivity persists (improper integral); (1/2pi) int log|e^{it}-1| = 0
v=mp.quad(lambda s:mp.log(abs(mp.expj(s)-1)),[0,mp.pi,2*mp.pi]); assert abs(v)<1e-8
# Lattice example F=sigma(z)/z for Z[i], zeros exactly at the nonzero lattice points, F(0)=1
q=mp.exp(-mp.pi); d0=mp.jtheta(1,0,q,1)
def logF(z): z=mp.mpc(z); return mp.re(mp.pi*z*z/2)+mp.log(abs(mp.jtheta(1,mp.pi*z,q)/(mp.pi*z*d0)))
print("log|F| near 0:",mp.nstr(logF(1e-6),5)); assert abs(logF(1e-6))<1e-5
for m,n in ((1,0),(1,1),(2,-1),(0,3)): 
    # simple zero: |F| scales linearly in the distance (offset 1e-3 -> 1e-6 lowers log|F| by log 1000)
    drop=logF(mp.mpc(m,n)+1e-3)-logF(mp.mpc(m,n)+1e-6); assert abs(drop-mp.log(1000))<2e-2
def S(R): return sum(np.log(R/abs(complex(a,b))) for a in range(-int(R)-1,int(R)+2) for b in range(-int(R)-1,int(R)+2) if 0<abs(complex(a,b))<R)
for R in (1.7,2.9,4.6):
    vals=[float(logF(R*mp.expj(s))) for s in np.arange(600)*2*np.pi/600]
    print("R=%.1f mean log|F|=%.4f  lattice sum=%.4f  max log|F|/R^2=%.3f"%(R,np.mean(vals),S(R),max(vals)/R**2))
    assert abs(np.mean(vals)-S(R))<2e-2 and max(vals)>=S(R)-1e-2
for R in (10.3,40.3,200.3): 
    print("R=%.1f S/R^2=%.4f (pi/2=1.5708), lower bound/R^2=%.4f"%(R,S(R)/R**2,np.log(2)*(np.pi*(R/2-2**-.5)**2-1)/R**2))
    assert S(R)>=np.log(2)*(np.pi*(R/2-2**-.5)**2-1)
print("OK")
