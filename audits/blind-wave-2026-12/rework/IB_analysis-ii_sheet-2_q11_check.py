import numpy as np
rng=np.random.default_rng(0); worst=0
for _ in range(100000):
    p=1+rng.exponential(3)*rng.integers(0,2); x=rng.normal(size=6)*rng.exponential(1,6)**3; y=rng.normal(size=6)*rng.exponential(1,6)**3
    if rng.random()<.2: y=x*rng.exponential(1)
    N=lambda v:(np.abs(v)**p).sum()**(1/p); worst=max(worst,N(x+y)/(N(x)+N(y)))
assert worst<=1+1e-12
p=.5;N=lambda v:(np.abs(v)**p).sum()**(1/p); e,f=np.array([1.,0]),np.array([0,1.]); assert N(e+f)==4>N(e)+N(f)
print("ex-2 q11: max ||x+y||/(||x||+||y||) over 1e5 trials, p>=1:",worst,"; p=1/2 counterexample 4 > 2")
