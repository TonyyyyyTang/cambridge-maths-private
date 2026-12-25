import numpy as np
rng=np.random.default_rng(3)
cnt=0
for _ in range(300):
    m,n=rng.integers(0,6,2)
    a=np.sqrt(rng.uniform(0,.95))*np.exp(2j*np.pi*rng.uniform())
    # z^m (z-a)^n - a(1-abar z)^n
    p=np.array([1+0j]);q=np.array([1+0j])
    for _ in range(n): p=np.polymul(p,[1,-a]); q=np.polymul(q,[-np.conj(a),1])
    p=np.polymul(p,[1]+[0]*m)
    r=np.roots(np.polysub(p,a*q)) if m+n else np.array([])
    assert (abs(r)<1).sum()==m+n,(m,n,a); cnt+=1
print('part (c):',cnt,'random (m,n,a) gave exactly m+n zeros in |z|<1')
# part (b): random polynomial g with |g|<1 on the disc; count zeros of g(z)-z; and argument-principle test of (a)
t=np.exp(2j*np.pi*np.arange(4096)/4096)
for _ in range(300):
    c=rng.normal(size=7)+1j*rng.normal(size=7); c*=.98/abs(np.polyval(c,t)).max()
    d=c.copy(); d[-2]-=1; assert (abs(np.roots(d))<1).sum()==1
    f=rng.normal(size=6)+1j*rng.normal(size=6); lo=abs(np.polyval(f,t)).min()
    g=c*lo
    assert (abs(np.roots(f))<1).sum()==(abs(np.roots(np.polyadd(f,g)))<1).sum()
print('parts (a),(b): 300 random cases each'); print('PASS')
