import sympy as sp, numpy as np
from scipy.linalg import eigh_tridiagonal
x=sp.symbols('x',real=True); h,m,K=sp.symbols('hbar m K',positive=True)
al=h/sp.sqrt(m*K); w=sp.sqrt(K/m)
for chi,E in((sp.exp(-x**2/2/al),h*w/2),(x*sp.exp(-x**2/2/al),3*h*w/2)):
    r=-h**2/2/m*sp.diff(chi,x,2)+K*x**2*chi/2-E*chi
    assert sp.simplify(r/sp.exp(-x**2/2/al))==0
# independent: discretised Hamiltonian, hbar=1.3,m=0.7,K=2.1; two lowest levels
H,M,k=1.3,.7,2.1; X=np.linspace(-9,9,6001); d=X[1]-X[0]
ev=eigh_tridiagonal(H*H/M/d**2+k*X**2/2,-H*H/2/M/d**2*np.ones(len(X)-1),select='i',select_range=(0,1))[0]
W=np.sqrt(k/M); print('numerical levels',ev,'predicted',[H*W/2,1.5*H*W])
assert np.allclose(ev,[H*W/2,1.5*H*W],rtol=1e-4)
chi=x*sp.exp(-x**2/2/al)
print('stationary',sp.solve(sp.diff(chi,x)*sp.exp(x**2/2/al),x),'inflexion',sp.solve(sp.simplify(sp.diff(chi,x,2)*sp.exp(x**2/2/al)),x))
print('PASS')
