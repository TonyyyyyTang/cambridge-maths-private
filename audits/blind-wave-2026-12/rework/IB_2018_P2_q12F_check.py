import numpy as np
from numpy.polynomial import chebyshev as Ch, polynomial as P
rng=np.random.default_rng(1)
# (a) McShane extension: random finite metric space in R^2, with random L-Lipschitz data on a subset
for trial in range(50):
    pts=rng.normal(size=(60,2)); d=np.linalg.norm(pts[:,None]-pts[None],axis=2)
    A=np.arange(15); v=rng.normal(size=15)
    dA=d[:15,:15]; m=~np.eye(15,dtype=bool)
    L=(np.abs(v[:,None]-v[None])[m]/dA[m]).max()
    F=(v[None,:]+L*d[:,:15]).min(axis=1)
    assert np.allclose(F[:15],v)
    M=~np.eye(60,dtype=bool)
    assert (np.abs(F[:,None]-F[None])[M]<=L*d[M]+1e-9).all()
print("(a) F=f on A and F is L-Lipschitz: 50 random spaces ok")
# (c) largest observed ratio sup_[0,1]|p'| / sup_[0,a]|p| stays bounded; compare with the
# Chebyshev value (2/a)T_n'(2/a-1) (which must be attained by p=T_n(2x/a-1))
X=np.linspace(0,1,2001)
for a in (1.0,0.5,0.2):
    Y=np.linspace(0,a,2001)
    for n in (1,2,3,4):
        c=np.zeros(n+1); c[n]=1
        bound=2/a*Ch.chebval(2/a-1,Ch.chebder(c))
        worst=0
        for _ in range(4000):
            q=rng.normal(size=n+1)      # Chebyshev coefficients on [0,a]
            r=np.abs(2/a*Ch.chebval(2*X/a-1,Ch.chebder(q))).max()/np.abs(Ch.chebval(2*Y/a-1,q)).max()
            worst=max(worst,r)
        att=np.abs(2/a*Ch.chebval(2*X/a-1,Ch.chebder(c))).max()/np.abs(Ch.chebval(2*Y/a-1,c)).max()
        assert worst<=bound*(1+1e-4) and abs(att-bound)<1e-6*bound
        print(f"(c) a={a} n={n}: worst random ratio {worst:.3f} <= {bound:.3f}")
