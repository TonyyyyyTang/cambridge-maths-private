"""Checks for the blind rework of IB/analysis-ii/sheet-2/qx02.
Exhaustive: all maps between all topologies on 3 points, for the logic of (b) and (c).
Samples on R for the epsilon-delta/neighbourhood translation in (a)."""
from itertools import combinations, product
import sympy as sp
P = range(3); full = frozenset(P)
subs = [frozenset(c) for r in range(4) for c in combinations(P, r)]
mid = [s for s in subs if s not in (frozenset(), full)]
tops = []
for mask in range(2**len(mid)):
    T = {frozenset(), full} | {m for i, m in enumerate(mid) if mask >> i & 1}
    if all(a | b in T and a & b in T for a in T for b in T):
        tops.append(T)
assert len(tops) == 29
def nbhd(N, p, T): return any(p in U and U <= N for U in T)
count = cont = 0
for S, T in product(tops, tops):
    for f in product(P, repeat=3):
        pre = lambda V: frozenset(p for p in P if f[p] in V)
        pt = all(nbhd(pre(V), p, S) for p in P for V in subs if nbhd(V, f[p], T))
        op = all(pre(V) in S for V in T)
        cl = all(full - pre(full - V) in S for V in T)
        assert pre(full - frozenset({0})) == full - pre(frozenset({0}))
        assert pt == op == cl
        count += 1; cont += pt
assert 0 < cont < count
# (a): f(x)=x^2 at a: delta=min(1, e/(2|a|+1)) puts B(a,delta) in f^{-1}(B(f(a),e))
for a in [sp.Rational(k, 3) for k in range(-9, 10)]:
    for e in (sp.Rational(1, 50), sp.Rational(1), sp.Rational(7)):
        dl = min(sp.Integer(1), e / (2 * abs(a) + 1))
        for s in range(-99, 100, 9):
            assert abs((a + dl * sp.Rational(s, 100))**2 - a**2) < e
# step function 1_{x>=0}: discontinuous at 0, and preimage of (1/2,3/2) is [0,oo), not a neighbourhood of 0
pre = sp.Interval(0, sp.oo)
assert not pre.interior.contains(0) and pre.interior.contains(1)
assert not pre.is_open
print(f"PASS IB/analysis-ii/sheet-2/qx02: {count} finite maps ({cont} continuous) agree; real samples agree")
