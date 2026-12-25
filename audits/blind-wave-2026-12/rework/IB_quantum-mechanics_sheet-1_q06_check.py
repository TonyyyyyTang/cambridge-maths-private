import numpy as np
from scipy.linalg import expm
hbar=0.7
E=np.array([1.3,2.9,4.1,6.0,7.7]); H=np.diag(E)
Q=np.zeros((5,5)); Q[1,0]=Q[0,1]=1
w,v=np.linalg.eigh(Q)
print("eigenvalues of Q (5-level truncation):",np.round(w,12)); assert np.allclose(w,[-1,0,0,0,1])
vp,vm=v[:,-1],v[:,0]
print("components chi+",vp,"chi-",vm)
for u in (vp,vm): assert np.isclose(u@H@u,(E[0]+E[1])/2)
for t in np.linspace(0,9,37):
    p=abs(vp@expm(-1j*H*t/hbar)@vp)**2
    assert np.isclose(p,np.cos((E[1]-E[0])*t/2/hbar)**2)
T=np.pi*hbar/(E[1]-E[0]); s=expm(-1j*H*T/hbar)@vp
print("P(+1 at T) =",abs(vp@s)**2,"  P(-1 at T) =",abs(vm@s)**2)
assert abs(vp@s)**2<1e-20 and np.isclose(abs(vm@s)**2,1)
print("ALL PASS")
