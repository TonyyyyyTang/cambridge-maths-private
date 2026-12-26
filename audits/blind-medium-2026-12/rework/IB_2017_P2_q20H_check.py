"""Brute-force check from the definition of X_n (renewal residual time)."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
law = {2: F(1,2), 3: F(1,3), 7: F(1,6)}          # gcd 1
mu = sum(k*p for k, p in law.items())
N = 7
joint = defaultdict(F)                            # law of (X_0..X_N) by enumeration of Y paths
for ys in product(law, repeat=N//2+1):            # S_4 >= 8 > N, so 4 variables suffice
    pr = F(1); S = [0]
    for y in ys: pr *= law[y]; S.append(S[-1]+y)
    joint[tuple(min(s for s in S if s >= n)-n for n in range(N+1))] += pr
def P(i, j): return law.get(j+1, F(0)) if i == 0 else F(int(j == i-1))
for path, pr in joint.items():
    q = F(int(path[0] == 0))
    for a, b in zip(path, path[1:]): q *= P(a, b)
    assert q == pr
assert sum(joint.values()) == 1
print("joint law of X_0..X_7 equals product of claimed transition probabilities:", len(joint), "paths")
# distribution of the chain run forward: E_0[T_0] by first return, and P(X_n=0)
def run(n, absorb):
    d = {0: 1.0}; out = []
    for _ in range(n):
        e = defaultdict(float)
        for i, m in d.items():
            for j in range(7):
                p = float(P(i, j))
                if p: e[j] += m*p
        out.append(e.get(0, 0.0))
        if absorb: e.pop(0, None)
        d = e
    return out, d
f, _ = run(60, True)
ET = sum((n+1)*x for n, x in enumerate(f)); print("E0[T0]", ET, "mu", float(mu)); assert abs(ET-float(mu)) < 1e-12
u, d = run(400, False); print("P(X_400=0)", u[-1], "1/mu", float(1/mu)); assert abs(u[-1]-float(1/mu)) < 1e-10
for i in range(7): assert abs(d.get(i,0) - float(sum(p for k,p in law.items() if k > i)/mu)) < 1e-10
print("stationary law P(Y>i)/mu confirmed")
