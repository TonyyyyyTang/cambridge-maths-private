import numpy as np, itertools
from fractions import Fraction as F
rng = np.random.default_rng(1)
def dens(x, th): return (2*th)**(-len(x)) if max(abs(v) for v in x) <= th else 0.0
# joint density depends on x only through (min,max), and only through max|x|
for n in (1, 2, 3, 6):
    for _ in range(300):
        x = rng.uniform(-2, 2, n)
        for th in rng.uniform(0.1, 3, 6):
            m, M = x.min(), x.max()
            assert dens(x, th) == (2*th)**(-n)*(m >= -th)*(M <= th) == (2*th)**(-n)*(max(-m, M) <= th)
            assert dens(x, th) == dens(-x, th)          # x and -x: identical likelihood
        assert max(-x.min(), x.max()) == max(-(-x).min(), (-x).max())
        assert (x.min(), x.max()) != ((-x).min(), (-x).max())   # but T differs
# discrete factorisation theorem + Rao-Blackwell, exact: Bernoulli(p)^3, T=sum, estimator X1
n = 3; cond = []
for p in (F(1, 5), F(1, 2), F(7, 9)):
    pr = {x: p**sum(x)*(1-p)**(n-sum(x)) for x in itertools.product((0, 1), repeat=n)}
    pt = {t: sum(q for x, q in pr.items() if sum(x) == t) for t in range(n+1)}
    cond.append({x: pr[x]/pt[sum(x)] for x in pr})
    rb = {t: sum(x[0]*pr[x] for x in pr if sum(x) == t)/pt[t] for t in pt}
    assert rb == {t: F(t, n) for t in pt}
    m1 = sum(q*(x[0]-p)**2 for x, q in pr.items()); m2 = sum(q*(rb[sum(x)]-p)**2 for x, q in pr.items())
    gap = sum(q*(x[0]-rb[sum(x)])**2 for x, q in pr.items())
    assert m1-m2 == gap > 0
assert cond[0] == cond[1] == cond[2]
print('PASS T sufficient; max|X_i| sufficient; T not a function of max|X_i|, so T not minimal; RB identity exact')
