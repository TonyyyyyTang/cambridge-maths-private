import numpy as np
from scipy.integrate import quad
def coef(g,n,pts): 
    re=quad(lambda x:g(x)*np.cos(n*x),-np.pi,np.pi,points=pts,limit=2000,epsabs=1e-10)[0]
    im=quad(lambda x:-g(x)*np.sin(n*x),-np.pi,np.pi,points=pts,limit=2000,epsabs=1e-10)[0]
    return (re+1j*im)*1/(2*np.pi)
s=2e-3; d=lambda x:np.exp(-x*x/(2*s*s))/(s*np.sqrt(2*np.pi))
print("1/2pi =",1/(2*np.pi))
for p in (0.3,-1,2,3,-2.5):
    pts=[k*s/abs(p) for k in (-12,-4,0,4,12)]
    c=[coef(lambda x:abs(p)*d(p*x),n,pts) for n in range(5)]
    print("single delta p=",p,np.round(np.real(c),5)); assert np.allclose(c,1/(2*np.pi),atol=2e-4 if abs(p)>=1 else 1e-3)
# periodic comb: |p| delta_per(px) for p=3 has spikes at 0,+-2pi/3
p=3
comb=lambda x:p*d((p*x+np.pi)%(2*np.pi)-np.pi)
pts=sorted(k*s/p+c for c in (-2*np.pi/3,0,2*np.pi/3) for k in (-12,-4,0,4,12))
c=[coef(comb,n,pts).real for n in range(7)]; print("comb p=3:",np.round(c,5),"(3/2pi =",round(3/2/np.pi,5),")")
assert np.allclose(c,[p/(2*np.pi) if n%p==0 else 0 for n in range(7)],atol=2e-4)
