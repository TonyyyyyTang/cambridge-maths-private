import numpy as np, sympy as sp
from scipy.linalg import eigh_tridiagonal
# finite differences, hbar=1, arbitrary m,a; Richardson extrapolated
m,a=1.7,2.3
def ev(N):
    d=a/N; return eigh_tridiagonal(np.full(N-1,1/(m*d*d)),np.full(N-2,-1/(2*m*d*d)),select='i',select_range=(0,5))[0]
num=(4*ev(2000)-ev(1000))/3; ex=np.array([n*n*np.pi**2/(2*m*a*a) for n in range(1,7)])
print("numeric",num); print("formula",ex); assert np.allclose(num,ex,rtol=1e-6)
x,A,M,h=sp.symbols('x a m hbar',positive=True); n=sp.symbols('n',integer=True,positive=True)
psi=sp.sqrt(2/A)*sp.sin(n*sp.pi*x/A); E=n**2*sp.pi**2*h**2/(2*M*A**2)
assert sp.simplify(-h**2/(2*M)*sp.diff(psi,x,2)-E*psi)==0 and sp.simplify(psi.subs(x,A))==0 and sp.simplify(sp.integrate(psi**2,(x,0,A)))==1
print("eigenfunction, boundary and normalisation OK")
