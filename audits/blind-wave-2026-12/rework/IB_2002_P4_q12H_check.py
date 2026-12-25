import numpy as np
rng=np.random.default_rng(3)
# (1) posterior by brute-force Bayes on a grid; minimise expected losses numerically
g=np.linspace(20,50,300001)[1:-1]
def est(x): 
    L=max(20,x.max()-1);H=min(50,x.min()+1); return L,H,(L+H)/2
for th,n in((33.3,5),(20.1,4),(49.95,3),(20.02,1),(49.9,1),(27.,40)):
    x=rng.uniform(th-1,th+1,n)
    w=np.ones_like(g)
    for xi in x: w*=.5*((g-1<xi)&(xi<g+1))
    w/=w.sum(); L,H,m=est(x); s=g[w>0]
    assert abs(s[0]-L)<2e-4 and abs(s[-1]-H)<2e-4 and np.ptp(w[w>0])<1e-12
    c=np.linspace(L,H,2001)
    W=w[w>0]; mean=(W*s).sum(); med=s[np.searchsorted(np.cumsum(W),.5)]
    sq=[(W*(s-a)**2).sum() for a in c[::20]]; ab=[(W*abs(s-a)).sum() for a in c[::20]]
    assert max(abs(mean-m),abs(med-m))<3e-4
    assert abs(c[::20][np.argmin(sq)]-m)<=(H-L)/100+1e-9 and abs(c[::20][np.argmin(ab)]-m)<=(H-L)/100+1e-9
    print(f"theta={th} n={n}: posterior U({L:.4f},{H:.4f}), estimate {m:.4f} OK")
# (2) Bayes risk by simulation against competitors
N=400000;n=3; th=rng.uniform(20,50,N); X=rng.uniform(-1,1,(N,n))+th[:,None]
L=np.maximum(20,X.max(1)-1);H=np.minimum(50,X.min(1)+1);m=(L+H)/2
for name,o in(("untruncated midrange",(X.max(1)+X.min(1))/2),("sample mean",X.mean(1))):
    for nm,f in(("sq",np.square),("abs",np.abs)):
        d=f(o-th)-f(m-th); assert d.mean()>0
        print(name,nm,"excess risk",d.mean(),"+/-",d.std()/N**.5)
print("ALL OK")
