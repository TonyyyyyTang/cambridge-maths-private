import numpy as np
from math import factorial
from scipy.integrate import solve_ivp, cumulative_trapezoid
a,b=0.,3.; N=6001; t=np.linspace(a,b,N); y0=np.array([.5,-.2])
# phi with |phi|<=1 everywhere, so R=b-a satisfies the hypothesis; Jacobian norm <= K=sqrt2, K(b-a)=4.24>1
phi=lambda s,u:np.array([np.cos(2*u[1]+s),np.sin(2*u[0])])/np.sqrt(2)
K=2/np.sqrt(2); R=b-a
nrm=lambda F:np.sqrt((F**2).sum(0))
for i0 in (0,2000,N-1):                    # t0 at left end, interior, right end
    t0=t[i0]
    def Tm(F):
        I=cumulative_trapezoid(phi(t,F),t,axis=1,initial=0)
        return y0[:,None]+I-I[:,[i0]]
    F=np.repeat(y0[:,None],N,1); G=y0[:,None]+np.array([np.sin(5*t),np.cos(3*t)])
    assert nrm(G-y0[:,None]).max()<=R
    D=nrm(F-G).max()
    for k in range(1,31):
        F,G=Tm(F),Tm(G)
        assert nrm(F-y0[:,None]).max()<=R+1e-9          # T maps M to M
        assert np.all(nrm(F-G)<=(K*abs(t-t0))**k/factorial(k)*D+1e-9)
    assert nrm(F-G).max()<1e-9                          # common fixed point
    for e in (a,b):
        if e!=t0:
            s=solve_ivp(phi,(t0,e),y0,rtol=1e-10,atol=1e-12).y[:,-1]
            assert np.linalg.norm(s-F[:,0 if e==a else -1])<1e-5
# closed ball is essential: phi=R/(b-a), t0=a, n=1 gives f(b)=y0+R on the sphere
assert abs((0+R/(b-a)*(b-a))-R)<1e-15
ks=[k for k in range(1,60) if (K*(b-a))**k/factorial(k)<1]
assert K*(b-a)>1 and ks
print("PASS sheet-2/qx36: |T^kf-T^kg|<=(K|t-t0|)^k/k! D(f,g); first contracting power here k =",ks[0])
