#!/usr/bin/env python3
"""Computational verification for IB/2024/P3/q1E (blind rework)."""

from itertools import product
import math


def mat_mul(A, B):
    m, k = len(A), len(A[0])
    n = len(B[0])
    assert len(B) == k
    return [
        [sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)]
        for i in range(m)
    ]


def det2(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def verify_part_ii():
    print("=== Part (ii): Smith Normal Form and Module Structure ===")
    A = [[-4, -6], [2, 2]]

    # Elementary integer row/column operations:
    # 1. R1 <-> R2
    E1 = [[0, 1], [1, 0]]
    # 2. R2 <- R2 + 2 R1
    E2 = [[1, 0], [2, 1]]
    # 3. C2 <- C2 - C1
    F1 = [[1, -1], [0, 1]]
    # 4. R2 <- -R2
    E3 = [[1, 0], [0, -1]]

    for name, M in [("E1", E1), ("E2", E2), ("E3", E3), ("F1", F1)]:
        d = det2(M)
        assert d in (-1, 1), f"{name} not unimodular: det={d}"

    P = mat_mul(E3, mat_mul(E2, E1))
    Q = F1
    D = mat_mul(mat_mul(P, A), Q)

    assert P == [[0, 1], [-1, -2]]
    assert Q == [[1, -1], [0, 1]]
    assert det2(P) == 1 and det2(Q) == 1
    assert D == [[2, 0], [0, 2]]
    print(f"P = {P}, det(P) = {det2(P)}")
    print(f"Q = {Q}, det(Q) = {det2(Q)}")
    print(f"P A Q = {D}")

    # Determinantal divisors cross-check
    delta1 = math.gcd(-4, -6, 2, 2)
    delta2 = abs(det2(A))
    assert delta1 == 2 and delta2 == 4
    d1 = delta1
    d2 = delta2 // delta1
    assert d1 == 2 and d2 == 2 and d2 % d1 == 0
    print(f"Determinantal divisors: Delta_1 = {delta1}, Delta_2 = {delta2} => d_1 = {d1}, d_2 = {d2}")

    # Alternate right-only unimodular transformation A * Q_alt = diag(2, 2)
    Q_alt = [[1, 3], [-1, -2]]
    assert det2(Q_alt) == 1
    assert mat_mul(A, Q_alt) == [[2, 0], [0, 2]]
    print(f"Alternate check: A * {Q_alt} = {mat_mul(A, Q_alt)} (det Q_alt = {det2(Q_alt)})")

    # Direct lattice verification for M = Z^2 / K where K = Z(-4, 2) + Z(-6, 2)
    # Check K = 2Z x 2Z explicitly:
    # r1 = (-4, 2), r2 = (-6, 2) are in 2Z x 2Z.
    # Conversely (2, 0) = r1 - r2 and (0, 2) = 3*r1 - 2*r2.
    r1 = (-4, 2)
    r2 = (-6, 2)
    assert (r1[0] - r2[0], r1[1] - r2[1]) == (2, 0)
    assert (3 * r1[0] - 2 * r2[0], 3 * r1[1] - 2 * r2[1]) == (0, 2)
    assert all(c % 2 == 0 for c in r1 + r2)

    # Check membership in K via exact integer solve of A * [u, v]^T = [x, y]^T
    # A^{-1} = (1/4) * [[2, 6], [-2, -4]]
    def in_K(x, y):
        num_u = 2 * x + 6 * y
        num_v = -2 * x - 4 * y
        if num_u % 4 != 0 or num_v % 4 != 0:
            return False
        u, v = num_u // 4, num_v // 4
        assert -4 * u - 6 * v == x and 2 * u + 2 * v == y
        return True

    # Verify in_K(x, y) <=> (x % 2 == 0 and y % 2 == 0) across a grid
    for x in range(-15, 16):
        for y in range(-15, 16):
            assert in_K(x, y) == (x % 2 == 0 and y % 2 == 0)

    # Enumerate cosets of K in Z^2 directly via equivalence classes on [-6, 6]^2
    reps = []
    for x in range(-6, 7):
        for y in range(-6, 7):
            if not any(in_K(x - rx, y - ry) for rx, ry in reps):
                reps.append((x, y))
    assert len(reps) == 4

    # Compute element orders in M = Z^2 / K
    orders = []
    for rx, ry in reps:
        k = 1
        while not in_K(k * rx, k * ry):
            k += 1
        orders.append(k)
    orders.sort()
    assert orders == [1, 2, 2, 2], f"Unexpected orders: {orders}"

    # Verify P induces an isomorphism Z^2 / K -> (Z/2Z)^2
    def phi(v):
        return (
            (P[0][0] * v[0] + P[0][1] * v[1]) % 2,
            (P[1][0] * v[0] + P[1][1] * v[1]) % 2,
        )

    # Well-defined on K
    for u in range(-4, 5):
        for v in range(-4, 5):
            k_vec = (-4 * u - 6 * v, 2 * u + 2 * v)
            assert phi(k_vec) == (0, 0)
    # Bijective on coset representatives
    images = {phi(r) for r in reps}
    assert images == {(0, 0), (0, 1), (1, 0), (1, 1)}
    print(f"Direct coset check: |M| = {len(reps)}, element orders = {orders} => M ~= Z/2Z (+) Z/2Z")


def prime_factorization(n):
    factors = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def partitions(n, max_part=None):
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    for first in range(min(n, max_part), 0, -1):
        for rest in partitions(n - first, first):
            yield (first,) + rest


def all_abelian_groups_of_order(n):
    """Return list of modulus tuples (m_1, ..., m_t) giving all isomorphism
    classes of abelian groups of order n in primary decomposition form."""
    if n == 1:
        return [()]
    pf = prime_factorization(n)
    prime_choices = []
    for p, exp in sorted(pf.items()):
        choices_p = [tuple(p ** a for a in part) for part in partitions(exp)]
        prime_choices.append(choices_p)
    groups = []
    for combo in product(*prime_choices):
        mods = tuple(m for tup in combo for m in tup)
        groups.append(mods)
    return groups


def add_tuple(a, b, mods):
    return tuple((x + y) % m for x, y, m in zip(a, b, mods))


def subgroup_closure(gens, mods):
    zero = (0,) * len(mods)
    sub = {zero}
    queue = [zero]
    while queue:
        cur = queue.pop()
        for g in gens:
            nxt = add_tuple(cur, g, mods)
            if nxt not in sub:
                sub.add(nxt)
                queue.append(nxt)
    return frozenset(sub)


def all_subgroups(mods):
    elems = list(product(*(range(m) for m in mods)))
    zero = (0,) * len(mods)
    subs = {frozenset([zero])}
    frontier = {frozenset([zero])}
    while frontier:
        next_frontier = set()
        for H in frontier:
            for g in elems:
                if g not in H:
                    H2 = subgroup_closure(list(H) + [g], mods)
                    if H2 not in subs:
                        subs.add(H2)
                        next_frontier.add(H2)
        frontier = next_frontier
    return subs


def is_cyclic_abelian(mods):
    """An abelian group Z/m1 (+) ... (+) Z/mt is cyclic iff its moduli are pairwise coprime."""
    for i in range(len(mods)):
        for j in range(i + 1, len(mods)):
            if math.gcd(mods[i], mods[j]) != 1:
                return False
    return True


def is_prime_power(n):
    if n <= 1:
        return False
    return len(prime_factorization(n)) == 1


def verify_part_iii():
    print("\n=== Part (iii): Indecomposable Finite Abelian Groups ===")
    checked_groups = 0
    indecomposable_list = []

    # Check n = 1 explicitly
    subs_1 = all_subgroups(())
    nontrivial_1 = [H for H in subs_1 if len(H) > 1]
    assert len(nontrivial_1) == 0
    print("n = 1 (trivial group {0}): 0 non-trivial subgroups (vacuously no direct-sum decomposition into two non-trivial subgroups; 1 = p^0).")

    # Exhaustively check every finite abelian group of order 2 <= n <= 36
    for n in range(2, 37):
        for mods in all_abelian_groups_of_order(n):
            checked_groups += 1
            subs = all_subgroups(mods)
            zero = (0,) * len(mods)
            nontrivial = [H for H in subs if 1 < len(H) < n]
            # Check directly whether G = H (+) K for two non-trivial subgroups H, K
            decomposable = False
            for i, H in enumerate(nontrivial):
                if n % len(H) != 0:
                    continue
                target_k = n // len(H)
                for K in nontrivial[i:]:
                    if len(K) == target_k and (H & K) == {zero}:
                        # Since H cap K = {0} and |H||K| = |G|, H + K = G
                        decomposable = True
                        break
                if decomposable:
                    break
            indecomposable = not decomposable
            expected = is_cyclic_abelian(mods) and is_prime_power(n)
            assert indecomposable == expected, (
                f"Mismatch for n={n}, mods={mods}: indecomposable={indecomposable}, expected={expected}"
            )
            if indecomposable:
                indecomposable_list.append((n, mods))

    print(f"Exhaustively verified all {checked_groups} isomorphism classes of finite abelian groups of orders 2..36.")
    print(f"Indecomposable groups found ({len(indecomposable_list)}): {[f'Z/{n}Z' for n, _ in indecomposable_list]}")

    # Check non-abelian remark: S_3 is not a direct product of two non-trivial subgroups
    from itertools import permutations

    s3 = list(permutations((0, 1, 2)))
    id_p = (0, 1, 2)

    def comp(p, q):
        return tuple(p[q[i]] for i in range(3))

    def s3_closure(gens):
        sub = {id_p}
        q = [id_p]
        while q:
            c = q.pop()
            for g in gens:
                nxt = comp(c, g)
                if nxt not in sub:
                    sub.add(nxt)
                    q.append(nxt)
        return frozenset(sub)

    s3_subs = {frozenset([id_p])}
    fr = {frozenset([id_p])}
    while fr:
        nf = set()
        for H in fr:
            for g in s3:
                if g not in H:
                    H2 = s3_closure(list(H) + [g])
                    if H2 not in s3_subs:
                        s3_subs.add(H2)
                        nf.add(H2)
        fr = nf

    # Internal direct product requires H, K normal (or elementwise commuting), H cap K = {e}, |H||K| = 6
    s3_nontrivial = [H for H in s3_subs if 1 < len(H) < 6]
    s3_direct_prod = False
    for H in s3_nontrivial:
        for K in s3_nontrivial:
            if len(H) * len(K) == 6 and (H & K) == {id_p}:
                commutes = all(comp(h, k) == comp(k, h) for h in H for k in K)
                if commutes:
                    s3_direct_prod = True
    assert not s3_direct_prod
    print("Non-abelian remark verified: S_3 (order 6) is NOT an internal direct product of two non-trivial subgroups.")


if __name__ == "__main__":
    verify_part_ii()
    verify_part_iii()
    print("\nALL CHECKS PASSED.")
