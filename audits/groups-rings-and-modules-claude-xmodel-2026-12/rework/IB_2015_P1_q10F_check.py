#!/usr/bin/env python3
"""Pure Python 3.13 computational verification for IB/2015/P1/q10F."""

import math
from collections import Counter


def divisors(n: int) -> list[int]:
    divs = []
    for d in range(1, int(math.isqrt(n)) + 1):
        if n % d == 0:
            divs.append(d)
            if d * d != n:
                divs.append(n // d)
    return sorted(divs)


def vp(n: int, p: int) -> int:
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def test_sylow_arithmetic() -> None:
    N = 2835
    assert N == (3**4) * 5 * 7, f"Factorization failed: {N}"
    m = 5 * 7
    assert m == 35 and math.gcd(3, m) == 1

    divs_m = divisors(m)
    assert divs_m == [1, 5, 7, 35]
    n3_candidates = [d for d in divs_m if d % 3 == 1]
    assert n3_candidates == [1, 7], f"Unexpected n_3 candidates: {n3_candidates}"

    # Check non-simplicity divisibility obstruction for n_3 = 7
    fact7 = math.factorial(7)
    assert fact7 == 5040
    assert fact7 % N != 0, "2835 should not divide 7!"
    assert vp(N, 3) == 4 and vp(fact7, 3) == 2
    min_3_part_kernel = 3 ** (vp(N, 3) - vp(fact7, 3))
    assert min_3_part_kernel == 9

    # Check Wielandt's binomial congruence C(p^a * m, p^a) == m (mod p)
    for p, a, mm in [(3, 4, 35), (2, 3, 5), (5, 2, 14), (7, 1, 405)]:
        assert math.gcd(p, mm) == 1
        c = math.comb((p**a) * mm, p**a)
        assert c % p == mm % p and c % p != 0

    # Supplementary: n_5 and n_7 candidates
    n5_candidates = [d for d in divisors(N // 5) if d % 5 == 1]
    n7_candidates = [d for d in divisors(N // 7) if d % 7 == 1]
    assert n5_candidates == [1, 21, 81]
    assert n7_candidates == [1, 15]

    print("1. Sylow arithmetic & Wielandt congruence checks PASSED:")
    print(f"   |G| = {N} = 3^4 * 5 * 7, m = {m}")
    print(f"   Divisors of 35: {divs_m}")
    print(f"   Divisors == 1 (mod 3) => possible n_3: {n3_candidates}")
    print(f"   7! = {fact7}, v_3(2835) = {vp(N, 3)} > v_3(7!) = {vp(fact7, 3)} => 9 | |ker(phi)|")
    print(f"   (Supplementary: n_5 in {n5_candidates}, n_7 in {n7_candidates})")


def test_realization_n3_equals_1() -> None:
    # G1 = C_2835 (additive mod 2835)
    N = 2835
    # Elements of order dividing 81 are multiples of 35
    syl3 = [x for x in range(N) if (81 * x) % N == 0]
    assert len(syl3) == 81
    assert syl3 == [35 * k for k in range(81)]
    print("2. Realization of n_3 = 1 (G_1 = C_2835) PASSED:")
    print(f"   Unique 3-Sylow subgroup has order {len(syl3)} and is normal in G_1.")


def test_realization_n3_equals_7() -> None:
    # H = C_7 rtimes C_3 with (x1, t1) * (x2, t2) = ((x1 + 2^t1 * x2) % 7, (t1 + t2) % 3)
    def h_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
        x1, t1 = a
        x2, t2 = b
        return ((x1 + pow(2, t1, 7) * x2) % 7, (t1 + t2) % 3)

    def h_inv(a: tuple[int, int]) -> tuple[int, int]:
        x, t = a
        t_inv = (-t) % 3
        x_inv = (-pow(2, t_inv, 7) * x) % 7
        return (x_inv, t_inv)

    H = [(x, t) for x in range(7) for t in range(3)]
    assert len(H) == 21
    h_id = (0, 0)

    # Full group axiom verification for H (21^3 = 9261 triples)
    for a in H:
        assert h_mul(h_id, a) == a and h_mul(a, h_id) == a
        ai = h_inv(a)
        assert h_mul(a, ai) == h_id and h_mul(ai, a) == h_id
    for a in H:
        for b in H:
            ab = h_mul(a, b)
            for c in H:
                assert h_mul(ab, c) == h_mul(a, h_mul(b, c))

    # Find ALL 3-Sylow subgroups of H (order 3)
    h_syl3 = set()
    for a in H:
        if a != h_id and h_mul(h_mul(a, a), a) == h_id:
            sub = frozenset([h_id, a, h_mul(a, a)])
            assert len(sub) == 3
            h_syl3.add(sub)
    assert len(h_syl3) == 7, f"Expected 7 Sylow 3-subgroups in H, got {len(h_syl3)}"

    # Full group G2 = H x C_27 x C_5 of order 2835
    def g_mul(u, v):
        (x1, t1, y1, z1) = u
        (x2, t2, y2, z2) = v
        xh, th = h_mul((x1, t1), (x2, t2))
        return (xh, th, (y1 + y2) % 27, (z1 + z2) % 5)

    def g_inv(u):
        x, t, y, z = u
        xh, th = h_inv((x, t))
        return (xh, th, (-y) % 27, (-z) % 5)

    def g_pow(u, k: int):
        res = (0, 0, 0, 0)
        base = u
        while k > 0:
            if k & 1:
                res = g_mul(res, base)
            base = g_mul(base, base)
            k >>= 1
        return res

    G2 = [(x, t, y, z) for x in range(7) for t in range(3) for y in range(27) for z in range(5)]
    assert len(G2) == 2835
    g_id = (0, 0, 0, 0)

    # Check element orders in G2
    order_counts = Counter()
    three_elements = set()
    for g in G2:
        for d in divisors(2835):
            if g_pow(g, d) == g_id:
                order_counts[d] += 1
                if 81 % d == 0:
                    three_elements.add(g)
                break

    # Build the 7 Sylow 3-subgroups of G2 as Q x C_27 x {0}
    syl3_list = sorted(
        [
            frozenset((x, t, y, 0) for (x, t) in Q for y in range(27))
            for Q in h_syl3
        ],
        key=lambda s: sorted(s),
    )
    assert len(syl3_list) == 7
    for P in syl3_list:
        assert len(P) == 81
        assert P.issubset(three_elements)
        # Verify subgroup closure
        for a in P:
            assert g_inv(a) in P
        # Check closure on generators/sample and full closure via 81x81? 6561 ops is instant!
        for a in P:
            for b in P:
                assert g_mul(a, b) in P

    # Verify union of these 7 Sylow 3-subgroups contains ALL 3-elements of G2
    assert set().union(*syl3_list) == three_elements
    # Verify any 3-element has z=0 and H-component of order 1 or 3, and every Sylow 3-subgroup
    # of G2 projects to a Sylow 3-subgroup of H (since |ker(proj_H)|_3 = 27, so |proj_H(P)| >= 3),
    # hence these 7 are ALL 3-Sylow subgroups of G2.
    # Also verify conjugation transitivity on syl3_list:
    P0 = syl3_list[0]
    orbit = set()
    for g in G2:
        gi = g_inv(g)
        conj = frozenset(g_mul(g_mul(g, p), gi) for p in P0)
        orbit.add(conj)
    assert orbit == set(syl3_list), "Conjugation action on Syl_3(G_2) must be transitive!"

    # Construct conjugation homomorphism phi: G2 -> S_7 and inspect kernel & image
    idx = {P: i for i, P in enumerate(syl3_list)}
    phi = {}
    kernel = []
    images = set()
    for g in G2:
        gi = g_inv(g)
        perm = tuple(
            idx[frozenset(g_mul(g_mul(g, p), gi) for p in P)]
            for P in syl3_list
        )
        assert sorted(perm) == list(range(7))
        phi[g] = perm
        images.add(perm)
        if perm == tuple(range(7)):
            kernel.append(g)

    # Verify phi is a homomorphism on a comprehensive set of pairs (generators x all G2)
    gens = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    for a in gens:
        for b in G2:
            ab = g_mul(a, b)
            comp = tuple(phi[a][phi[b][i]] for i in range(7))
            assert phi[ab] == comp

    # Verify kernel properties
    K = set(kernel)
    assert len(K) == 135
    assert len(K) % 9 == 0
    assert 1 < len(K) < len(G2)
    assert len(images) == 21
    assert len(K) * len(images) == len(G2)
    assert math.factorial(7) % len(images) == 0
    # Verify K is normal in G2
    for g in gens:
        gi = g_inv(g)
        for k in K:
            assert g_mul(g_mul(g, k), gi) in K

    print("3. Realization of n_3 = 7 (G_2 = (C_7 rtimes C_3) x C_27 x C_5) PASSED:")
    print(f"   |G_2| = {len(G2)}, number of 3-Sylow subgroups = {len(syl3_list)}")
    print(f"   Conjugation homomorphism phi: G_2 -> S_7 has |im(phi)| = {len(images)}, |ker(phi)| = {len(K)}")
    print(f"   ker(phi) is a proper non-trivial normal subgroup (9 | {len(K)}, 1 < {len(K)} < {len(G2)}).")
    print(f"   Element order distribution in G_2: {dict(sorted(order_counts.items()))}")


if __name__ == "__main__":
    test_sylow_arithmetic()
    test_realization_n3_equals_1()
    test_realization_n3_equals_7()
    print("\nALL CHECKS PASSED.")
