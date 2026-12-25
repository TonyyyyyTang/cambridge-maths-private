import numpy as np, sympy as sp
from scipy.linalg import expm
# amplitude from an explicit matrix model (Q matrix, propagator), no use of the closed form
hb=1.0
Q=np.zeros((4,4)); Q[0,1]=Q[1,0]=1
w,V=np.linalg.eigh(Q); chi=V[:,np.argmax(w)]; assert abs(w.max()-1)<1e-12
for E1,E2 in [(1.,2.),(0.3,5.1),(-2.,0.7)]:
    H=np.diag([E1,E2,7.,9.]); T=np.pi*hb/(E2-E1)
    A=lambda n: chi@expm(-1j*H*T/(n*hb))@chi
    assert abs(A(1))<1e-12
    r=[abs(A(n)-(1-1j*T*(E1+E2)/(2*hb*n)))*n**2 for n in (50,100,200,400)]
    lim=(T/hb)**2*(E1**2+E2**2)/4
    assert abs(r[-1]-lim)<0.02*lim          # remainder is really O(1/n^2)
    # sequential projections, starting from chi_+
    P=np.outer(chi,chi)
    for n in (1,2,10,100,3000):
        U=expm(-1j*H*T/(n*hb)); v=chi.astype(complex)
        for _ in range(n): v=P@(U@v)
        p=np.vdot(v,v).real
        assert abs(p-np.cos(np.pi/(2*n))**(2*n))<1e-9
        print(E1,E2,n,round(p,6))
    assert p>0.999
n=sp.symbols('n',positive=True)
assert sp.limit(sp.exp(2*n*sp.log(sp.cos(sp.pi/(2*n)))),n,sp.oo)==1
print("PASS q07")
