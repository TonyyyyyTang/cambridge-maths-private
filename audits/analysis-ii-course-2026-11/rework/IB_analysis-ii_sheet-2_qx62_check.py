import sympy as sp
from mpmath import mp, mpf, polylog, pi
n=sp.symbols('n',positive=True,integer=True)
assert sp.limit(n**2/(n+1)**2,n,sp.oo)==1           # ratio test: radius 1
assert sp.summation(1/n**2,(n,1,sp.oo))==sp.pi**2/6 # M-test majorant
assert sp.limit(sp.Rational(11,10)**n/n**2,n,sp.oo)==sp.oo # terms unbounded for x = 1.1
mp.dps=30
for N in (5,50,500):
    tail=pi**2/6-sum(mpf(1)/k**2 for k in range(1,N+1))
    assert 0<tail<mpf(1)/N
    for i in range(-99,100):
        x=mpf(i)/100
        s=mpf(0)
        for k in range(N,0,-1): s=(s+mpf(1)/k**2)*x
        assert abs(polylog(2,x)-s)<=tail+mpf(10)**-20
print("PASS: sum x^n/n^2 has radius 1 and sup-tail at most sum_{n>N}1/n^2 < 1/N")
