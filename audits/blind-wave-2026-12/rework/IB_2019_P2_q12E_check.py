import numpy as np
norm=lambda x,p:np.abs(x).max() if p==np.inf else (np.abs(x)**p).sum()**(1/p)
# witnesses x^(n)=(1,..,1,0,..): ratios must blow up
for p,q in [(1,np.inf),(3,np.inf),(1,2),(2,2.5),(5,7)]:
    r=[norm(np.ones(n),p)/norm(np.ones(n),q) for n in (10,10**3,10**6)]
    e=1/p-(0 if q==np.inf else 1/q)
    print(p,q,["%.3f"%t for t in r]); assert np.allclose(r,[n**e for n in (10,10**3,10**6)])
    assert r[0]<r[1]<r[2]
# one-sided bound ||x||_q<=||x||_p
rng=np.random.default_rng(0)
for _ in range(2000):
    x=rng.standard_normal(rng.integers(1,40)); p,q=np.sort(rng.uniform(1,9,2))
    assert norm(x,q)<=norm(x,p)*(1+1e-12) and norm(x,np.inf)<=norm(x,q)*(1+1e-12)
print("OK")
