import numpy as np
rng=np.random.default_rng(5)
D=lambda u,v: np.linalg.norm(np.asarray(u)-np.asarray(v))
# (a)
A=rng.normal(size=(30,3)); rho=lambda p: min(D(p,z) for z in A)
for _ in range(300):
    p,q=rng.normal(size=(2,3))*2; assert abs(rho(p)-rho(q))<=D(p,q)+1e-12
# (b) quadrilateral inequality
for _ in range(1000):
    x,y,u,v=rng.normal(size=(4,3)); assert abs(D(x,y)-D(u,v))<=D(x,u)+D(y,v)+1e-12
# (c) swap metric: x=0,y=1,x_k=1/k (so x_1=y), plus extra points
X=[0.0,1.0]+[1/k for k in range(2,60)]+[2.5,-3.0]
phi=lambda t: 1.0 if t==0.0 else 0.0 if t==1.0 else t
d1=lambda s,t: abs(phi(s)-phi(t))
for s in X:
    for t in X:
        assert (d1(s,t)==0)==(s==t) and d1(s,t)==d1(t,s)
        for w in X: assert d1(s,t)<=d1(s,w)+d1(w,t)+1e-12
assert all(abs(d1(1/k,1.0)-1/k)<1e-15 for k in range(2,60)) and d1(1.0,1.0)==0
assert min(d1(1/k,0.0) for k in range(2,60))>=0.5
# (d) C=T_n(2n-1) works and is attained by p(x)=T_n(2nx-1)
def T(n,t): return np.polynomial.chebyshev.chebval(t,[0]*n+[1])
for n in range(1,8):
    C=T(n,2*n-1)
    nodes=(1+np.cos(np.pi*np.arange(n+1)/n))/(2*n)
    g=np.linspace(0,1,2001)
    leb=sum(abs(np.prod([(g-nodes[j])/(nodes[i]-nodes[j]) for j in range(n+1) if j!=i],axis=0)) for i in range(n+1))
    assert abs(leb.max()/C-1)<1e-6
    s=np.linspace(0,1/n,2001)
    assert abs(max(abs(T(n,2*n*s-1)))-1)<1e-9
    for _ in range(200):
        p=rng.normal(size=n+1)
        assert max(abs(np.polyval(p,g)))<=C*max(abs(np.polyval(p,s)))*(1+1e-4)
print("PASS (a),(b) inequalities; (c) swap metric; (d) sharp C=T_n(2n-1) for n=1..7")
