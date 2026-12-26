import numpy as np
from scipy.integrate import solve_ivp
rng=np.random.default_rng(1)
# matching equations solved as a 4x4 linear system (hbar=m=1), compared with the claimed T; also direct ODE integration
for _ in range(200):
    E=rng.uniform(.05,5); a=rng.uniform(.05,6); k=np.sqrt(2*E); K=np.sqrt(2*(E+3*E))
    e=np.exp
    M=np.array([[-1,1,1,0],[1j*k,1j*K,-1j*K,0],[0,e(1j*K*a),e(-1j*K*a),-e(1j*k*a)],
                [0,1j*K*e(1j*K*a),-1j*K*e(-1j*K*a),-1j*k*e(1j*k*a)]],complex)
    Rr,_,_,t=np.linalg.solve(M,np.array([1,1j*k,0,0],complex))
    T=16/(16+9*np.sin(a*np.sqrt(8*E))**2)
    assert abs(abs(t)**2-T)<1e-10 and abs(abs(Rr)**2+T-1)<1e-10
for E,a in((.7,1.3),(2.,.4)):
    k=np.sqrt(2*E)
    s=solve_ivp(lambda x,u:[u[1],-2*(4*E)*u[0]],(a,0),np.array([1,1j*k],complex),rtol=1e-11,atol=1e-12)
    psi,d=s.y[:,-1]; inc=(psi+d/(1j*k))/2
    j=np.imag(np.conj(s.y[0])*s.y[1]); assert np.ptp(j)<1e-8
    assert abs(1/abs(inc)**2-16/(16+9*np.sin(a*np.sqrt(8*E))**2))<1e-8
print("PASS: linear system (200 random cases), R+T=1, ODE integration, j constant in well")
