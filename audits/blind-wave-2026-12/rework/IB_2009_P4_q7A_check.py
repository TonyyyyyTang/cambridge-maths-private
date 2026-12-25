import numpy as np
from scipy.integrate import solve_ivp
m,w,l,R,B,g,z0=0.05,.3,4.,.02,.35,9.81,3.5
xh=np.array([1.,0,0])
Bf=lambda z: B*xh if z>=0 else 0*xh
def flux(z,N=20000):
    s=(np.arange(N)+.5)/N*l+z-l; return B*w*l/N*np.count_nonzero(s>=0)
def force(z,v,N=400):
    # EMF from the flux rule; force summed over directed segments, circulation right-handed about +x
    I=-(Bf(z)@xh)*w*v/R
    P=[(0,0,z-l),(0,w,z-l),(0,w,z),(0,0,z)]; F=np.zeros(3)
    for i in range(4):
        p,q=np.array(P[i],float),np.array(P[(i+1)%4],float); d=(q-p)/N
        for k in range(N): F+=I*np.cross(d,Bf((p+(k+.5)*d)[2]))
    return F,I
h=.05
for z in(3.,1.7): assert abs((flux(z+h)-flux(z-h))/(2*h)-B*w)<2e-3*B*w
assert np.dot(np.cross([0,w,0],[0,0,l]),xh)>0   # orientation bottom -> right side is +x
for v in(-1.,2.):
    F,I=force(2.3,v); print("v",v,"I",I,"F",F,"predicted Fz",-B*B*w*w*v/R)
    assert np.allclose(F,[0,0,-B*B*w*w*v/R],atol=1e-10)
vT=m*g*R/(B*w)**2; tau=m*R/(B*w)**2
f=lambda t,y:[y[1],-g+force(y[0],y[1],20)[0][2]/m]
s=solve_ivp(f,(0,.8),[z0,0],rtol=1e-8,atol=1e-10,dense_output=True)
t=np.linspace(0,.8,50);zz,vv=s.sol(t)
assert zz.min()>0
assert np.allclose(vv,-vT*(1-np.exp(-t/tau)),atol=1e-6)
assert np.allclose(zz,z0-vT*t+vT*tau*(1-np.exp(-t/tau)),atol=1e-6)
print("terminal speed",vT,"numerical speed at end",-vv[-1],"top at",zz[-1])
assert abs(vv[-1]+vT)<1e-3*vT and abs((B*w*vT)**2/R-m*g*vT)<1e-12
print("ALL OK")
