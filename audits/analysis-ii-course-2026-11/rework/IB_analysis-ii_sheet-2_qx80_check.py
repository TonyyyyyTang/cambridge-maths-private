import numpy as np, itertools
from fractions import Fraction as F
from math import floor
# rational within 1/q of a real, hence a rational in any interval of length >1/q
rng=np.random.default_rng(0)
for _ in range(2000):
    a=rng.uniform(-100,100); w=10**rng.uniform(-5,1); q=floor(1/w)+1
    r=F(floor(q*a)+1,q); assert a<r<a+w+1e-12
# piecewise-linear interpolation with rational values at k/n
fs=[(lambda x:np.sqrt(x),lambda d:np.sqrt(d)),(lambda x:np.sin(20*x),lambda d:20*d),(lambda x:np.abs(x-1/np.pi),lambda d:d)]
X=np.linspace(0,1,200001)
for f,w in fs:
    for eps in (0.5,0.1,0.02):
        n=1
        while w(1/n)>=eps/3: n+=1
        q=int(3/eps)+1; nod=np.arange(n+1)/n
        v=np.array([float(F(floor(q*float(f(z))),q)) for z in nod])
        assert np.all(abs(v-f(nod))<eps/3)
        assert np.max(abs(np.interp(X,nod,v)-f(X)))<2*eps/3+1e-9
# distinct 0-1 vectors are at sup-distance exactly 1
V=list(itertools.product((0,1),repeat=7))
assert all(max(abs(p-q) for p,q in zip(u,v))==1 for u,v in itertools.combinations(V,2))
print("PASS rational density, 2*eps/3 interpolation bound, 0-1 sequences 1-separated")
