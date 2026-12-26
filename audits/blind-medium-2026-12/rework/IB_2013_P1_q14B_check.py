import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.linalg import eigvals
x=sp.symbols('x'); 
for n in range(1,6):
    assert sp.simplify(2/sp.pi*sp.integrate(x*sp.sin(n*x),(x,0,sp.pi))-sp.Rational(2*(-1)**(n+1),n))==0
# eigenvalues from Chebyshev collocation of -y''-2y' (independent of the formula)
N=40;k=np.arange(N+1);t=np.cos(np.pi*k/N);c=np.r_[2,np.ones(N-1),2]*(-1)**k
X=np.tile(t,(N+1,1)).T;D=np.outer(c,1/c)/(X-X.T+np.eye(N+1));D-=np.diag(D.sum(1))
s=(t+1)*np.pi/2;D=D*2/np.pi;L=-(D@D)-2*D;A=L[1:-1,1:-1]
ev=np.sort(eigvals(A).real)[:6];print('eigenvalues',ev.round(8));assert np.allclose(ev,1+np.arange(1,7)**2,atol=1e-6)
# weight e^{2x}: orthogonality
for m in range(1,5):
    for n in range(1,5):
        v=quad(lambda z:np.exp(2*z)*np.exp(-z)*np.sin(m*z)*np.exp(-z)*np.sin(n*z),0,np.pi)[0]
        assert abs(v-(np.pi/2 if m==n else 0))<1e-10
# solve BVP by collocation, compare with series and closed form
y=np.zeros(N+1);y[1:-1]=np.linalg.solve(A,(s*np.exp(-s))[1:-1])
n=np.arange(1,20001)
ser=np.array([np.exp(-z)*np.sum(2*(-1.0)**(n+1)/(n*(n*n+1.0))*np.sin(n*z)) for z in s])
cl=np.exp(-s)*(s-np.pi*np.sinh(s)/np.sinh(np.pi))
print('max errors series, closed form',abs(y-ser).max(),abs(y-cl).max());assert abs(y-ser).max()<1e-7 and abs(y-cl).max()<1e-9
print('PASS')
