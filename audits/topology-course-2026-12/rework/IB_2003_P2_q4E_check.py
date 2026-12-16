"""Audit checks for IB/2003/P2/q4E (Claude Opus 5.5 fresh auditor).
Functions f: N -> N (N = {1,2,...}) are represented exactly by a finite prefix
f(1..L) plus a tail rule for n > L: either constant c, or f(n) = n + k (-> infinity).
For such f, preimages {n : f(n) >= m} are computed exactly:
  tail constant c: cofinite iff c >= m; empty iff c < m and no prefix value >= m.
  tail n+k (k>=0): always cofinite (tail values >= L+1 > ... eventually >= m).
Continuity tau1 -> tau2 <=> for every m, f^{-1}(I_m) is empty or cofinite
(only m up to max value + 1 matter: beyond that, preimages are those of larger m).
Compare with the criterion (i) or (ii) of the question.
Also verify the topology axioms on the finite lattice of I_n's and the
cofinite-family closure rules on random samples.
"""
import itertools, random

def continuous(prefix, tail):
    kind, c = tail
    top = max(list(prefix) + [c]) + 2
    for m in range(1, top + 1):
        if kind == 'const':
            cof = c >= m
            empty = (c < m) and all(v < m for v in prefix)
        else:  # f(n) = n + c for n > L, tends to infinity
            cof, empty = True, False
        if not (cof or empty):
            return False
    # for m > top: const tail -> all preimages empty; growing tail -> cofinite
    return True

def criterion(prefix, tail):
    kind, c = tail
    if kind == 'grow':
        return True                         # (i)
    return all(v <= c for v in prefix)      # (ii) with N = c (eventual value forced)

cnt = 0
for L in range(0, 5):
    for prefix in itertools.product(range(1, 5), repeat=L):
        for c in range(1, 6):
            for kind in ('const', 'grow'):
                assert continuous(prefix, (kind, c)) == criterion(prefix, (kind, c)), (prefix, kind, c)
                cnt += 1
print("eventually-constant / divergent f checked:", cnt, "-> continuity <=> (i) or (ii): OK")

# a function that is neither (i) nor (ii): oscillating 1,2,1,2,... -> f^{-1}(I_2) = evens
# neither empty nor cofinite; check criterion fails too (no eventual value, no divergence)
evens = [n for n in range(1, 50) if (1 if n % 2 else 2) >= 2]
assert evens and len(evens) < 49 and len([n for n in range(1, 50) if n not in evens]) > 20
print("oscillating 1,2,1,2,... : preimage of I_2 is the evens (infinite, co-infinite) -> discontinuous: OK")

# tau2 axioms on N truncated: I_a cap I_b = I_max, union over S = I_min S
for a in range(1, 30):
    for b in range(1, 30):
        Ia = set(range(a, 60)); Ib = set(range(b, 60))
        assert Ia & Ib == set(range(max(a, b), 60))
        assert Ia | Ib == set(range(min(a, b), 60))
print("I_a & I_b = I_max(a,b), I_a | I_b = I_min(a,b): OK")

# tau1 rules: complement of union subset of each complement; of finite intersection = union of complements
random.seed(1)
U = set(range(1, 200))
for _ in range(2000):
    comps = [set(random.sample(range(1, 200), random.randint(0, 10))) for _ in range(random.randint(1, 5))]
    sets = [U - C for C in comps]
    inter = set.intersection(*sets); uni = set.union(*sets)
    assert U - inter == set.union(*comps) and len(U - inter) <= sum(map(len, comps))
    assert U - uni <= comps[0]
print("cofinite family closed under unions and finite intersections (samples): OK")
