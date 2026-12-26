import numpy as np
from scipy.integrate import quad
import sympy as sp
a=1.3
al=1/np.sqrt(a); psi=lambda n,x: al*np.sin(np.pi*n*(x+a)/(2*a))
for n in range(1,5):
    for m in range(1,5): assert abs(quad(lambda x:psi(n,x)*psi(m,x),-a,a)[0]-(n==m))<1e-9
N=np.sqrt(3/a**3)
def c(n): return 2*np.sqrt(3)/(n*np.pi)*((-1.)**(n+1)-2*np.sin(n*np.pi/2)/(n*np.pi))
num=[quad(lambda x:N*x*psi(n,x),0,a,limit=200)[0] for n in range(1,13)]
assert np.allclose(num,[c(n) for n in range(1,13)],atol=1e-9)
P=1-num[0]**2-num[1]**2; pi=np.pi
claim=1-15/pi**2+48/pi**3-48/pi**4; print("P",P,claim); assert abs(P-claim)<1e-9
# energies in units hbar^2 pi^2/(m a^2): n^2/8 >1 iff n>=3
assert [n for n in range(1,6) if n*n/8>1]==[3,4,5]
# E_n: -psi''/2 = E psi
x,A,n=sp.symbols('x a n',positive=True); f=sp.sin(sp.pi*n*(x+A)/(2*A))
assert sp.simplify(-f.diff(x,2)/2/f-n**2*sp.pi**2/(8*A**2))==0
p=np.arange(1,2_000_001.); s=np.where(p%2==0,1,-1)
S=np.sum(1/p**2+4/(2*p-1)**2*(1+2*s/((2*p-1)*pi))**2)
print("sum",S,pi**2/3); assert abs(S-pi**2/3)<2e-6
print("PASS")
