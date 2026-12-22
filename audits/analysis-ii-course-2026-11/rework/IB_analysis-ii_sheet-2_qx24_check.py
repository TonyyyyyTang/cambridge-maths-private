"""Nothing is computable here; finite sanity tests of both statements (no substitute for the proofs)."""
from fractions import Fraction as F
from itertools import combinations, product
# (i) every topology on 3 points, every eventually periodic sequence (preperiod<=1, period<=3)
X = (0, 1, 2)
subs = [frozenset(c) for r in range(4) for c in combinations(X, r)]
tops = []
for mask in range(1 << 8):
    T = {subs[i] for i in range(8) if mask >> i & 1}
    if frozenset() in T and frozenset(X) in T and all(a & b in T and a | b in T for a in T for b in T):
        tops.append(T)
assert len(tops) == 29
def limits(T, recurring):   # a is a limit iff each open U containing a contains all recurring values
    return {a for a in X if all(recurring <= U for U in T if a in U)}
nonunique = 0
for T in tops:
    for per in range(1, 4):
        for s in product(X, repeat=per):
            L = limits(T, frozenset(s)); nonunique += len(L) > 1
            for k in range(1, per+1):
                for sub in combinations(s, k):  # recurring values of a subsequence
                    assert L <= limits(T, frozenset(sub))
assert nonunique > 0   # limits need not be unique, so the statement is about each limit
# (ii) exact epsilon/2 bookkeeping for x_n = sum_{k<=n} (-1/2)^k -> 2/3, subsequence n_j = j^2
xs = [sum(F(-1, 2)**k for k in range(n+1)) for n in range(150)]
lim = F(2, 3)
for e in range(1, 40):
    eps = F(1, 2**e)
    N = next(N for N in range(100) if all(abs(xs[m]-xs[n]) < eps/2 for m in (N, N+1) for n in range(N, 110)))
    N = N + 1
    assert all(abs(xs[m]-xs[n]) < eps/2 for m in range(N, 110) for n in range(N, 110))
    j = next(j for j in range(1, 11) if j*j >= N and abs(xs[j*j]-lim) < eps/2)
    assert all(abs(xs[n]-lim) <= abs(xs[n]-xs[j*j]) + abs(xs[j*j]-lim) < eps for n in range(N, 110))
# the Cauchy hypothesis is needed: (-1)^n has a convergent subsequence but consecutive terms are 2 apart
z = [(-1)**n for n in range(50)]
assert set(z[::2]) == {1} and all(abs(z[n+1]-z[n]) == 2 for n in range(49))
print("PASS: limits inherited by subsequences in all 29 topologies on 3 points; exact epsilon/2 argument verified on a sample; Cauchy hypothesis needed")
