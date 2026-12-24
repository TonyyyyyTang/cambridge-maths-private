"""Attempted falsification of (a), and the coefficient inequality behind the second proof of (b)(ii)."""
import numpy as np
rng=np.random.default_rng(1)
# (a) random polynomials f, z0=0. Find the largest disc where |f'-f'(0)|<|f'(0)|, look for near-collisions.
worst=9
for _ in range(200):
    n=rng.integers(2,7); c=rng.normal(size=n+1)+1j*rng.normal(size=n+1)
    d=np.array([k*c[k] for k in range(1,n+1)])
    f=lambda z: sum(c[k]*z**k for k in range(n+1)); fp=lambda z: sum(d[k]*z**k for k in range(n))
    th=np.exp(1j*np.linspace(0,2*np.pi,721)); lo,hi=0,1
    while np.abs(fp(hi*th)-d[0]).max()<abs(d[0]): hi*=2
    for _ in range(50):
        m=(lo+hi)/2
        if np.abs(fp(m*th)-d[0]).max()<abs(d[0]): lo=m   # max principle: circle suffices
        else: hi=m
    z=.999*lo*np.sqrt(rng.random(300))*np.exp(2j*np.pi*rng.random(300))
    i,j=np.triu_indices(300,1)
    q=np.abs((f(z[i])-f(z[j]))/(z[i]-z[j]))/abs(d[0]); worst=min(worst,q.min())
print("(a) least |difference quotient|/|f'(z0)| over 200 polynomials:",worst); assert worst>0
# z+z^2/2: f(z1)=f(z2) iff z1+z2=-2: impossible in |z|<1 (|f'-1|=|z|<1)
# without the hypothesis injectivity fails: radius 1.5 contains the pair -1 +/- .4i
g=lambda z:z+z*z/2
assert abs(g(-1+.4j)-g(-1-.4j))<1e-14; print("(a) hypothesis is needed: z+z^2/2 is not 1-1 on |z|<1.5")
# (b)(ii) |c_n|R^n <= 4 max(M(R),0) - 2u(0), u=Re sum c_n z^n
for _ in range(500):
    n=rng.integers(1,8); c=rng.normal(size=n+1)+1j*rng.normal(size=n+1); R=3*rng.random()+.1
    z=R*np.exp(2j*np.pi*np.arange(4000)/4000); u=sum(c[k]*z**k for k in range(n+1)).real
    rhs=4*max(u.max(),0)-2*c[0].real
    assert all(abs(c[k])*R**k<=rhs+1e-6 for k in range(1,n+1))
print("(b)(ii) coefficient inequality holds in 500 random cases")
