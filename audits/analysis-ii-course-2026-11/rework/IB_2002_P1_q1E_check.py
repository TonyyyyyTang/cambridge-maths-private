import numpy as np
f=lambda n,x: np.clip(n*x,-1,1)
rng=np.random.default_rng(1)
for n in (1,3,10,200):
    x,y=rng.uniform(-5,5,(2,50000))
    assert np.all(abs(f(n,x)-f(n,y))<=n*abs(x-y)+1e-12)      # n-Lipschitz
    # exact value 1/2 at 1/(2n): distance 1/2 from the limit sgn, so not uniform
    assert abs(f(n,1/(2*n))-0.5)<1e-15
for x in (-2.,-1e-3,0.,1e-3,2.):
    N=int(1/abs(x))+2 if x else 1
    for n in (N,2*N,10*N): assert f(n,x)==np.sign(x)          # pointwise limit sgn
print("PASS: f_n=clip(nx) is n-Lipschitz, tends pointwise to sgn, not uniformly")
