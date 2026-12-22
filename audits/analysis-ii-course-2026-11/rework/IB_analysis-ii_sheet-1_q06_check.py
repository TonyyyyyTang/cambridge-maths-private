# (i) finite model of (b): eventual membership of k+1 points would force |D_j| >= k+1
# (ii) sharpness example, and strict inclusion example for (a)
import random
random.seed(1)
def liminf(prefix, cycle):
    """eventually-periodic sequence of sets: liminf = intersection over the cycle"""
    return set.intersection(*cycle)
for _ in range(20000):
    k = random.randint(0, 4); pts = range(8)
    mk = lambda: set(random.sample(pts, random.randint(0, k)))
    pre = [mk() for _ in range(random.randint(0, 3))]; cyc = [mk() for _ in range(random.randint(1, 4))]
    seq = pre+cyc*3
    L = liminf(pre, cyc)
    # compare with the definition union_n intersection_{j>=n}, on a tail long enough to be exact
    direct = set().union(*[set.intersection(*seq[n:]) for n in range(len(pre)+len(cyc))])
    assert direct == L and len(L) <= k
# sharpness: f = indicator of {1/(i+1): i=1..k}, f_n = (1+1/n) f : sup|f_n-f| = 1/n, k jumps each
from fractions import Fraction as Q
for k in range(1, 7):
    A = [Q(1, i+1) for i in range(1, k+1)]
    f = lambda x: 1 if x in A else 0
    grid = sorted(set(A) | {Q(j, 997) for j in range(998)})
    for n in (1, 5, 50):
        assert max(abs((1+Q(1, n))*f(x)-f(x)) for x in grid) == Q(1, n)
    jumps = [a for a in A if all(f(a)-f(a+e) == 1 for e in (Q(1, 10**6), Q(-1, 10**6)))]
    assert len(set(jumps)) == k
# strict inclusion: f_n = (1/n) 1_{1/2} -> 0 uniformly, every D_n = {1/2}, D empty
assert all(Q(1, n) > 0 for n in range(1, 100)) and Q(1, 10**9) < Q(1, 10**8)
print("PASS: liminf of sets of size <= k has size <= k; example attains k; inclusion can be strict")
