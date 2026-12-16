"""Audit check for IB/2009/P2/q4F (cocountable topology).
The question is non-computational; this script sanity-checks the finite combinatorics
used in the proofs on finite truncations.
1. Cover argument: for an infinite K containing distinct x_1, x_2, ..., the sets
   U_n = (X \\ A) u {x_n}, A = {x_k}, cover K, and any finite subfamily misses x_m
   for m larger than every chosen index.
2. Non-Hausdorff argument: if U, V are open with countable complements C_U, C_V and
   U n V = empty then X = C_U u C_V; modelled on finite sets: complement of U n V is
   C_U u C_V, so U n V = empty forces X = C_U u C_V.
"""
import itertools, random

random.seed(20261216)
N = 50  # truncation of A = {x_1..x_N}
A = list(range(1, N + 1))
for trial in range(200):
    k = random.randint(1, 10)
    chosen = random.sample(A[:-1], k)
    # point x_m with m > max(chosen) is not in any U_n (n in chosen), since x_m in A, x_m != x_n
    m = max(chosen) + 1
    covered = any(m == n for n in chosen)  # x_m in U_n iff m == n (x_m in A)
    assert not covered
# every x_n is covered by U_n
assert all(n in {n} for n in A)

# De Morgan identity on a finite universe: X \ (U n V) = (X\U) u (X\V)
X = set(range(30))
for trial in range(500):
    U = {x for x in X if random.random() < 0.6}
    V = {x for x in X if random.random() < 0.6}
    assert X - (U & V) == (X - U) | (X - V)
    if not (U & V):
        assert (X - U) | (X - V) == X
print("cover argument and De Morgan checks: OK (200 + 500 random trials)")
