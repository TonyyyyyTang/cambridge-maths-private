import sympy as sp, numpy as np
from scipy.linalg import expm
N = 6
O = sp.zeros(N); O[0, 0] = O[0, 1] = O[1, 0] = O[1, 1] = 1
assert O.eigenvals() == {2: 1, 0: N-1} and O*O == 2*O and O.T == O
v = sp.Matrix([1, 1]+[0]*(N-2))/sp.sqrt(2); w = sp.Matrix([1, -1]+[0]*(N-2))/sp.sqrt(2)
assert O*v == 2*v and O*w == sp.zeros(N, 1) and v.dot(v) == 1 == w.dot(w) and v.dot(w) == 0
E1, E2, t, h = sp.symbols('E1 E2 t hbar', real=True)
amp = (sp.exp(-sp.I*E1*t/h)+sp.exp(-sp.I*E2*t/h))/2
P = sp.expand(amp*sp.conjugate(amp))
assert sp.simplify((P-sp.cos((E2-E1)*t/(2*h))**2).rewrite(sp.exp)) == 0
# time evolution by matrix exponential, in a rotated basis so H and O are not in the energy basis
rng = np.random.default_rng(1)
Qm, _ = np.linalg.qr(rng.normal(size=(N, N))+1j*rng.normal(size=(N, N)))
En = np.array([.7, 1.9, 2.3, 3.1, 4.4, 5.])
H = Qm@np.diag(En)@Qm.conj().T; On = Qm@np.array(O, float)@Qm.conj().T
lam, W = np.linalg.eigh(On); f = W[:, -1]; assert abs(lam[-1]-2) < 1e-12
for tt in (.3, 1.7, np.pi/(En[1]-En[0]), 9.):
    p = abs(f.conj()@expm(-1j*H*tt)@f)**2
    assert abs(p-np.cos((En[1]-En[0])*tt/2)**2) < 1e-10
# expansion formula solves the equation for random initial data
a0 = rng.normal(size=N)+1j*rng.normal(size=N)
assert np.allclose(expm(-1j*H*1.3)@(Qm@a0), Qm@(a0*np.exp(-1j*En*1.3)))
print("PASS IB_2012_P1_q15C")
