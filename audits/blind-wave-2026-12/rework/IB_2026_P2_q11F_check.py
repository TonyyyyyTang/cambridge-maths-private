"""(1) explicit counterexample to the 'assumed fact' read literally; (2) quadrant claims and endpoint values for F."""
import numpy as np
rng=np.random.default_rng(1); t=np.linspace(0,1,4001)
gam=np.where(t[:,None]<=.5,np.c_[2*t,0*t],np.c_[1+0*t,2*t-1])
dlt=gam[:,::-1]
# (i) images meet only at the corners
D=np.linalg.norm(gam[::20,None]-dlt[None,::20],axis=2)
hits={tuple(np.round(gam[::20][i],9)) for i in np.argwhere(D<1e-12)[:,0]}
assert hits=={(0.,0.),(1.,1.)},hits
# (1) F=exp(i pi(x-y-1/2)) is continuous on Q, yet covers the two closed semicircles
F=lambda p:np.exp(1j*np.pi*(p[:,0]-p[:,1]-.5))
def covers(z,sign):
    a=np.sort(np.angle(sign*z)); return (sign*z.real).min()>-1e-9 and a[0]<-np.pi/2+1e-3 and a[-1]>np.pi/2-1e-3 and np.diff(a).max()<2e-3
assert covers(F(gam),1) and covers(F(dlt),-1)
print("literal 'fact' fails: exp(i pi(x-y-1/2)) sends gamma onto right and delta onto left closed semicircle; F(0,0)=F(1,1)=",np.round(F(gam[[0,-1]]),9))
# (2) random paths: sign pattern of G=alpha(s)-beta(t) on the boundary, endpoints
def path(a,b):
    w=t[:,None]; p=a*(1-w)+b*w
    for k in range(1,6): p=p+rng.normal(size=2)*np.sin(np.pi*k*w)*.4
    return np.clip(p,0,1)
for _ in range(300):
    al=path(np.array([0,0.]),np.array([1,1.])); be=path(np.array([0,1.]),np.array([1,0.]))
    bottom=al-be[0]; right=al[-1]-be; left=al[0]-be; top=al-be[-1]
    assert min(bottom[:,0].min(),right[:,0].min(),-left[:,0].max(),-top[:,0].max())>-1e-9
    assert np.allclose(al[0]-be[0],[0,-1]) and np.allclose(al[-1]-be[-1],[0,1])
    d=min(np.linalg.norm(al[::10,None]-be[None,::10],axis=2).min(1)); assert d<.1   # they do (nearly, on a grid) meet
print("300 random path pairs: half-plane signs, endpoints (0,-1),(0,1) and near-intersection OK")
