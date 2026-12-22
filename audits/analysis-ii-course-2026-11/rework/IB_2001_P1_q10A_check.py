import sympy as sp, numpy as np
from scipy.integrate import trapezoid
m,n,t,s=sp.symbols('m n t s',positive=True)
# m>n: x_m-x_n = (m-n)t on [0,1/m], 1-nt on [1/m,1/n], 0 elsewhere
I=sp.integrate(((m-n)*t)**2,(t,0,1/m))+sp.integrate((1-n*t)**2,(t,1/m,1/n))
assert sp.simplify(I-(m-n)**2/(3*m**2*n))==0
def x(k,t): return np.clip(k*t,0,1)
T=np.linspace(-1,1,2_000_001)
for a,b in [(1,2),(3,7),(5,50),(20,400)]:
    d2=trapezoid((x(b,T)-x(a,T))**2,T)
    assert abs(d2-(b-a)**2/(3*b*b*a))<1e-6
    assert d2<1/a
# distance to the discontinuous step tends to 0: 1/(3n)
assert sp.simplify(sp.integrate((1-n*t)**2,(t,0,1/n))-1/(3*n))==0
# d1 does not see it as Cauchy: sup|x_{2n}-x_n| = 1/2
for k in (1,4,16,64): assert abs(np.max(np.abs(x(2*k,T)-x(k,T)))-.5)<1e-3
# triangle inequality, random trigonometric polynomials, both metrics
rng=np.random.default_rng(1); u=np.linspace(0,1,4001)
B=np.array([np.cos(j*np.pi*u) for j in range(6)])
for _ in range(300):
    p,q,r=(rng.normal(size=6)@B for _ in range(3))
    for d in (lambda f,g:np.max(abs(f-g)), lambda f,g:np.sqrt(trapezoid((f-g)**2,u))):
        assert d(p,r)<=d(p,q)+d(q,r)+1e-12
print("PASS IB/2001/P1/q10A: d2(x_m,x_n)^2=(m-n)^2/(3m^2 n)<1/n; metric inequalities sampled")
