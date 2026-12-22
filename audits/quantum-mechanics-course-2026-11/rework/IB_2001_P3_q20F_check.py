from sympy import *
E1,E2,E3,t=symbols('E1 E2 E3 t',real=True); h=symbols('hbar',positive=True)
S=Matrix([[7,24,0],[24,-7,0],[0,0,0]])  # psi_3 stands for the kernel n>=3
assert S.T==S and S.eigenvals()=={25:1,-25:1,0:1}
low=Matrix([3,-4,0])/5; up=Matrix([4,3,0])/5
assert S*low==-25*low and S*up==25*up and low.dot(low)==1 and low.dot(up)==0
U=diag(*[exp(-I*E*t/h) for E in (E1,E2,E3)]); H=diag(E1,E2,E3)
psi=U*low
assert simplify(I*h*diff(psi,t)-H*psi)==zeros(3,1)
amp=(low.T*psi)[0]; P=expand(amp*conjugate(amp))
target=(337+288*cos((E1-E2)*t/h))/625
assert simplify(expand((P-target).rewrite(exp)))==0
amp2=(up.T*psi)[0]
assert simplify(expand((amp2*conjugate(amp2)+P-1)))==0   # zero is never obtained
assert target.subs(t,0)==1 and Rational(337-288,625)==Rational(49,625)
# independent numerical route: matrix exponential with made-up energies
import numpy as np
from scipy.linalg import expm
Hn=np.diag([1.3,2.9,4.1]); Sn=np.array(S.tolist(),float); w,V=np.linalg.eigh(Sn); v=V[:,0]
assert abs(w[0]+25)<1e-12
for tt in (0.0,0.4,1.7,6.2):
    p=abs(v@expm(-1j*Hn*tt)@v)**2
    assert abs(p-(337+288*np.cos((1.3-2.9)*tt))/625)<1e-12
print("PASS eigenvalues 25,-25,0; repeat probability (337+288 cos wt)/625")
