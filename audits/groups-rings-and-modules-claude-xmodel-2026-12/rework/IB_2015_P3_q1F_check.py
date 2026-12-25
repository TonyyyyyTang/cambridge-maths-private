#!/usr/bin/env python3
"""
Computational verification for IB/2015/P3/q1F (Groups, Rings and Modules).
Pure Python 3.13 (no third-party dependencies).

Verifies:
1. Truncated finite-stage verification of the non-Noetherian example
   R = Q[X_1, X_2, ...] with ascending chain I_n = (X_1, ..., X_n):
   - Exact multivariate polynomial arithmetic over Q.
   - Evaluation homomorphism eps_n: X_{n+1} -> 1, X_i -> 0 (i != n+1)
     preserves 1, +, * on test polynomials, vanishes identically on I_n,
     and sends X_{n+1} to 1 != 0, witnessing I_1 < I_2 < ... < I_8.
   - Any finite subset S of I = (X_1, X_2, ...) fails to generate X_{N+1}
     where N is the largest indeterminate index occurring in S.
2. Finite Noetherian ring sanity checks (Z/12Z, Z/36Z, and the non-PID
   Noetherian ring F_2[X, Y]/(X^2, XY, Y^2)):
   - Full ideal lattice enumeration.
   - Verification that every ideal is finitely generated and every strictly
     ascending chain terminates.
"""

from fractions import Fraction
from itertools import product


# ---------------------------------------------------------------------------
# 1. Multivariate polynomials over Q (sparse dict: sorted ((var, exp), ...) -> Fraction)
# ---------------------------------------------------------------------------

def mp_trim(p):
    return {m: Fraction(c) for m, c in p.items() if c != 0}


def mp_const(c):
    c = Fraction(c)
    return {(): c} if c != 0 else {}


def mp_var(i):
    return {((i, 1),): Fraction(1)}


def mp_add(a, b):
    res = dict(a)
    for m, c in b.items():
        res[m] = res.get(m, Fraction(0)) + c
    return mp_trim(res)


def mp_mul_monom(m1, m2):
    d = dict(m1)
    for v, e in m2:
        d[v] = d.get(v, 0) + e
    return tuple(sorted((v, e) for v, e in d.items() if e != 0))


def mp_mul(a, b):
    res = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            m = mp_mul_monom(m1, m2)
            res[m] = res.get(m, Fraction(0)) + c1 * c2
    return mp_trim(res)


def mp_eval(p, assign):
    """Evaluate polynomial p at variable assignment dict var -> Fraction (default 0)."""
    total = Fraction(0)
    for m, c in p.items():
        term = c
        for v, e in m:
            term *= Fraction(assign.get(v, 0)) ** e
        total += term
    return total


def mp_max_var(p):
    mv = 0
    for m in p:
        for v, _ in m:
            if v > mv:
                mv = v
    return mv


# Verify evaluation homomorphism eps_n on test polynomials and I_n for n = 1..8
sample_polys = [
    mp_add(mp_const(3), mp_mul(mp_var(1), mp_var(2))),
    mp_add(mp_mul(mp_var(3), mp_var(3)), mp_var(5)),
    mp_add(mp_const(-2), mp_mul(mp_var(4), mp_var(6))),
    mp_add(mp_var(2), mp_mul(mp_const(Fraction(1, 2)), mp_var(7))),
]

for n in range(1, 9):
    assign = {n + 1: Fraction(1)}  # X_{n+1} -> 1, all other X_i -> 0
    # Check homomorphism axioms on sample polynomials
    assert mp_eval(mp_const(1), assign) == 1
    for f in sample_polys:
        for g in sample_polys:
            assert mp_eval(mp_add(f, g), assign) == mp_eval(f, assign) + mp_eval(g, assign)
            assert mp_eval(mp_mul(f, g), assign) == mp_eval(f, assign) * mp_eval(g, assign)

    # Check every generator of I_n maps to 0, and arbitrary R-linear combination maps to 0
    comb = {}
    for i in range(1, n + 1):
        xi = mp_var(i)
        assert mp_eval(xi, assign) == 0
        fi = sample_polys[i % len(sample_polys)]
        comb = mp_add(comb, mp_mul(fi, xi))
    assert mp_eval(comb, assign) == 0

    # Meanwhile X_{n+1} maps to 1 != 0, proving X_{n+1} not in I_n
    assert mp_eval(mp_var(n + 1), assign) == 1

# Also check finite subset S of I = (X_1, X_2, ...) cannot generate I
finite_S = [
    mp_add(mp_var(1), mp_mul(mp_var(2), mp_var(4))),
    mp_mul(mp_var(3), mp_var(3)),
    mp_add(mp_var(2), mp_mul(mp_const(5), mp_var(6))),
]
# Every g in S has zero constant term (so lies in I)
for g in finite_S:
    assert mp_eval(g, {}) == 0
N_max = max(mp_max_var(g) for g in finite_S)
assert N_max == 6
# Any R-linear combination of S vanishes under X_7 -> 1, others -> 0, while X_7 -> 1
assign_next = {N_max + 1: Fraction(1)}
for g in finite_S:
    assert mp_eval(g, assign_next) == 0
assert mp_eval(mp_var(N_max + 1), assign_next) == 1

print("1. Non-Noetherian polynomial ring R = Q[X_1, X_2, ...] checks passed:")
print("   - Verified eps_n is a ring homomorphism vanishing on I_n = (X_1, ..., X_n) with eps_n(X_{n+1}) = 1 for n=1..8.")
print(f"   - Verified finite subset S subset I with max variable index {N_max} cannot generate X_{N_max+1}.")


# ---------------------------------------------------------------------------
# 2. Finite Noetherian rings: ideal lattice, FG, and ACC check
# ---------------------------------------------------------------------------

def check_finite_ring(name, elements, add_fn, mul_fn, zero):
    """Enumerate all ideals of a finite commutative ring and verify FG & ACC."""
    # Generate principal ideals first
    principal = {}
    for a in elements:
        ideal = frozenset(mul_fn(r, a) for r in elements)
        principal[a] = ideal

    # Close under sums of ideals to find all ideals
    ideals = set(principal.values())
    frontier = set(ideals)
    while frontier:
        new_frontier = set()
        for I in frontier:
            for J in list(ideals):
                S = frozenset(add_fn(x, y) for x in I for y in J)
                if S not in ideals:
                    ideals.add(S)
                    new_frontier.add(S)
        frontier = new_frontier

    # Verify every found set really is an ideal
    for I in ideals:
        assert zero in I
        for x in I:
            for y in I:
                assert add_fn(x, y) in I
            for r in elements:
                assert mul_fn(r, x) in I

    # Compute minimum number of generators for each ideal
    min_gens = {}
    for I in ideals:
        if I == frozenset([zero]):
            min_gens[I] = 0
        elif I in principal.values():
            min_gens[I] = 1
        else:
            # Find smallest k such that I = sum of k principal ideals
            found = None
            p_sub = [P for P in set(principal.values()) if P <= I and P != frozenset([zero])]
            for k in range(2, len(p_sub) + 1):
                # Check sums of k elements
                def search(start, depth, cur):
                    if depth == 0:
                        return cur == I
                    for idx in range(start, len(p_sub)):
                        nxt = frozenset(add_fn(x, y) for x in cur for y in p_sub[idx])
                        if search(idx + 1, depth - 1, nxt):
                            return True
                    return False
                if search(0, k, frozenset([zero])):
                    found = k
                    break
            assert found is not None
            min_gens[I] = found

    # Compute longest strictly ascending chain of ideals (verifying ACC)
    ideals_list = sorted(ideals, key=len)
    dp = {I: 1 for I in ideals_list}
    for I in ideals_list:
        for J in ideals_list:
            if I < J:
                dp[J] = max(dp[J], dp[I] + 1)
    max_chain_len = max(dp.values())
    max_gen_needed = max(min_gens.values())
    return len(ideals), max_gen_needed, max_chain_len


# (a) Z/12Z and Z/36Z
for m in (12, 36):
    elems = list(range(m))
    n_id, max_g, max_ch = check_finite_ring(
        f"Z/{m}Z", elems, lambda a, b, m=m: (a + b) % m, lambda a, b, m=m: (a * b) % m, 0
    )
    assert max_g == 1  # Every ideal of Z/mZ is principal
    print(f"2. Ring Z/{m}Z: {n_id} ideals, max generators = {max_g}, max strict ascending chain length = {max_ch}")

# (b) Non-PID Noetherian ring R = F_2[X, Y] / (X^2, XY, Y^2), 8 elements: (a, b, c) <-> a + bX + cY
elems_f2 = list(product((0, 1), repeat=3))
def f2_add(u, v):
    return ((u[0] ^ v[0]), (u[1] ^ v[1]), (u[2] ^ v[2]))
def f2_mul(u, v):
    # (a + bX + cY)(d + eX + fY) = ad + (ae + bd)X + (af + cd)Y mod (X^2, XY, Y^2)
    return (u[0] & v[0], (u[0] & v[1]) ^ (u[1] & v[0]), (u[0] & v[2]) ^ (u[2] & v[0]))

n_id, max_g, max_ch = check_finite_ring("F_2[X,Y]/(X^2,XY,Y^2)", elems_f2, f2_add, f2_mul, (0, 0, 0))
assert n_id == 6, f"Expected 6 ideals in F_2[X,Y]/(X^2,XY,Y^2), got {n_id}"
assert max_g == 2, f"Expected maximal ideal (X, Y) to need 2 generators, got {max_g}"
print(f"3. Ring F_2[X,Y]/(X^2,XY,Y^2): {n_id} ideals, max generators = {max_g} (non-principal!), max strict chain length = {max_ch}")

print("\nALL CHECKS PASSED.")
