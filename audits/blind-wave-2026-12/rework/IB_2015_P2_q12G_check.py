import numpy as np
from fractions import Fraction as Q
rng=np.random.default_rng(2)
A=rng.normal(size=(40,3)); B=rng.normal(size=(40,3))
d=lambda p,S:np.min(np.linalg.norm(S-p,axis=1))
for _ in range(5000):
    p,q=rng.normal(size=(2,3))*3
    assert abs(d(p,A)-d(q,A))<=np.linalg.norm(p-q)+1e-12
assert all(d(a,A)<d(a,B) for a in A) and all(d(b,B)<d(b,A) for b in B)
print("Lipschitz bound and separation test passed")
# A={2,3,..}, B={n+1/n}: disjoint, separated points (closed), distances 1/n
N=2000; b=[n+Q(1,n) for n in range(2,N)]
assert all(z.denominator!=1 for z in b) and all(b[i+1]-b[i]>=Q(1,2) for i in range(len(b)-1))
gap=[min(z-(z.numerator//z.denominator),(z.numerator//z.denominator)+1-z) for z in b]
assert all(k>0 for k in gap); print("min gap over n<%d:"%N,min(gap)," all positive")
