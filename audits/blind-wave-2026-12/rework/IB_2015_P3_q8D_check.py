import numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(2);C=1/np.sqrt(5)
p1=C*np.array([1,2.]);p2=C*np.array([2,-1.])
assert np.allclose([p1@p1,p2@p2,p1@p2],[1,1,0])
for _ in range(200):
    E1,E2,t,hb=rng.uniform(.1,5,4)
    psi=expm(-1j*np.diag([E1,E2])*t/hb)@p1; th=(E2-E1)*t/hb
    assert np.isclose(abs(psi[1])**2,.8)
    assert np.isclose(abs(p1@psi)**2,(17+8*np.cos(th))/25)
    assert np.isclose(abs(p2@psi)**2,8*(1-np.cos(th))/25)
    assert np.isclose(abs(p1@psi)**2,1-16/25*np.sin(th/2)**2)
print("200 random cases (matrix exponential) agree")
