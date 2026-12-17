"""Blind audit check for IB/2018/P4/q13E (Claude Opus 5.5 fresh auditor).

1. U_m cap U_n = U_gcd(m,n) if gcd >= 2, else empty   (2 <= m, n <= 400).
2. On the divisor-closed truncation X_N = {2..N} (N = 16), the family of unions of
   U_n (n <= N) equals the family of divisor-closed (down-closed) subsets and is
   closed under union and intersection and contains {} and X_N.
3. Not Hausdorff: every open set containing 4 contains 2.
4. Not compact: any finite subfamily of {U_n} misses max(n_i)+1.
5. Path n -> nm -> m: gamma = n on [0,1/2), nm at 1/2, m on (1/2,1].
   With pieces L=[0,1/2), M={1/2}, R=(1/2,1], a union of pieces is open in [0,1]
   iff it does not contain M without both L and R.  Each half-path restricted to
   [0,1/2] or [1/2,1] is also checked (open in the half iff M present => the
   other piece present).  Checked for every down-closed S in X_N, all nm <= N.
"""
from math import gcd
from itertools import combinations

# 1
for m in range(2, 401):
    for n in range(2, 401):
        I = {d for d in range(2, min(m, n) + 1) if m % d == 0 and n % d == 0}
        g = gcd(m, n)
        exp = {d for d in range(2, g + 1) if g % d == 0} if g >= 2 else set()
        assert I == exp, (m, n)
print("1. U_m cap U_n = U_gcd or empty: OK for 2<=m,n<=400")

# 2
N = 16
XN = list(range(2, N + 1))
U = {n: frozenset(d for d in XN if n % d == 0) for n in XN}
def downclosed(S):
    return all(d in S for n in S for d in U[n])
allsubs = [frozenset(c) for r in range(len(XN) + 1) for c in combinations(XN, r)]
dc = {S for S in allsubs if downclosed(S)}
unions = set()
for S in allsubs:            # union of U_n over n in S
    unions.add(frozenset().union(*[U[n] for n in S]) if S else frozenset())
assert unions == dc
assert frozenset() in dc and frozenset(XN) in dc
dcl = list(dc)
assert all(a | b in dc and a & b in dc for a in dcl for b in dcl)
print(f"2. N={N}: unions of U_n = down-closed sets ({len(dc)} of them); topology axioms OK")

# 3
assert all(2 in S for S in dc if 4 in S)
print("3. every open set containing 4 contains 2 -> not Hausdorff")

# 4
import random
random.seed(1)
for _ in range(2000):
    ns = random.sample(range(2, 500), random.randint(1, 8))
    cover = set().union(*[{d for d in range(2, n + 1) if n % d == 0} for n in ns])
    assert max(ns) + 1 not in cover
print("4. finite subfamilies of {U_n} never cover max+1 -> not compact")

# 5
def open_full(pieces):
    return ('M' not in pieces) or ({'L', 'R'} <= pieces)
def open_left(pieces):   # subspace [0,1/2] with pieces L, M
    return ('M' not in pieces) or ('L' in pieces)
def open_right(pieces):  # subspace [1/2,1] with pieces M, R
    return ('M' not in pieces) or ('R' in pieces)
pairs = [(n, m) for n in XN for m in XN if n * m <= N]
cnt = 0
for n, m in pairs:
    for S in dc:
        pre = set()
        if n in S: pre.add('L')
        if n * m in S: pre.add('M')
        if m in S: pre.add('R')
        assert open_full(pre), (n, m, S)
        assert open_left(pre & {'L', 'M'}) and open_right(pre & {'M', 'R'})
        cnt += 1
print(f"5. path n->nm->m continuous: {len(pairs)} pairs x {len(dc)} open sets = {cnt} checks OK")
print("ALL CHECKS PASSED")
