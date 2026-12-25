#!/usr/bin/env python3
"""
Computational verification for IB/2026/P2/q9E:
Exhaustively checks Sylow's First & Second Theorems (part a),
parts (b)(i), (b)(ii), (b)(iii) including explicit orbit decompositions of H on G/H,
and counterexamples for part (c) across a suite of finite groups and primes.
"""

from collections import defaultdict
from itertools import permutations


def prime_factors(n):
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


def perm_mul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p):
    inv = [0] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    return tuple(inv)


def perm_sign(p):
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return 1 if inv % 2 == 0 else -1


def build_group_table(elements, mul, identity):
    idx_of = {e: i for i, e in enumerate(elements)}
    n = len(elements)
    table = [[idx_of[mul(elements[i], elements[j])] for j in range(n)] for i in range(n)]
    inv = [0] * n
    id_idx = idx_of[identity]
    for i in range(n):
        for j in range(n):
            if table[i][j] == id_idx:
                inv[i] = j
                break
    return n, table, inv, id_idx


def all_subgroups_fast(n, table, inv, id_idx):
    """Fast subgroup enumeration on integer-indexed Cayley table."""
    def gen_sub(gens):
        sub = {id_idx}
        for g in gens:
            sub.add(g)
        q = list(sub)
        while q:
            a = q.pop()
            row = table[a]
            for g in gens:
                p1 = row[g]
                if p1 not in sub:
                    sub.add(p1)
                    q.append(p1)
                p2 = table[g][a]
                if p2 not in sub:
                    sub.add(p2)
                    q.append(p2)
        return frozenset(sub)

    sub_gens = {}
    for g in range(n):
        H = gen_sub((g,))
        if H not in sub_gens:
            sub_gens[H] = (g,)

    queue = list(sub_gens.keys())
    idx = 0
    while idx < len(queue):
        H = queue[idx]
        idx += 1
        gens_H = sub_gens[H]
        for g in range(n):
            if g in H:
                continue
            K = gen_sub(gens_H + (g,))
            if K not in sub_gens:
                sub_gens[K] = gens_H + (g,)
                queue.append(K)
    return list(sub_gens.keys())


def conjugate_sub(g, H, table, inv):
    ginv = inv[g]
    return frozenset(table[table[g][h]][ginv] for h in H)


def normaliser(H, n, table, inv):
    return frozenset(g for g in range(n) if conjugate_sub(g, H, table, inv) == H)


def left_cosets(H, n, table):
    cosets = set()
    for g in range(n):
        cosets.add(frozenset(table[g][h] for h in H))
    return list(cosets)


def orbits_H_on_G_mod_H(H, n, table):
    cosets = left_cosets(H, n, table)
    unvisited = set(cosets)
    orbits = []
    while unvisited:
        start = next(iter(unvisited))
        orb = set()
        for h in H:
            img = frozenset(table[h][x] for x in start)
            orb.add(img)
        orbits.append(orb)
        unvisited -= orb
    return orbits


def verify_group(name, elements, mul, identity):
    n, table, inv, id_idx = build_group_table(elements, mul, identity)
    subs = all_subgroups_fast(n, table, inv, id_idx)
    by_order = defaultdict(list)
    for H in subs:
        by_order[len(H)].append(H)

    pf = prime_factors(n)
    # Also test one prime not dividing |G| for part (b)(iii) on H={e}
    extra_p = 2
    while extra_p in pf:
        extra_p += 1
        while any(extra_p % d == 0 for d in range(2, extra_p)):
            extra_p += 1

    # Check (b)(iii) for extra_p (only p-subgroup is {e})
    triv = frozenset([id_idx])
    N_triv = normaliser(triv, n, table, inv)
    assert len(N_triv) == n
    assert (n // 1) % extra_p == (len(N_triv) // 1) % extra_p

    for p, a in pf.items():
        m = n // (p ** a)
        assert m % p != 0

        # Part (a): Sylow I
        syl_p = by_order[p ** a]
        assert len(syl_p) >= 1, f"{name}, p={p}: Sylow I failed"

        # Part (a): Sylow II (all p-subgroups contained in a conjugate of P0; all Sylow p-subgroups conjugate)
        P0 = syl_p[0]
        p_subs = []
        for k in range(a + 1):
            p_subs.extend(by_order[p ** k])
        conj_P0 = {conjugate_sub(g, P0, table, inv) for g in range(n)}
        assert conj_P0 == set(syl_p), f"{name}, p={p}: Sylow II conjugacy failed"
        for Q in p_subs:
            assert any(Q.issubset(P) for P in conj_P0), f"{name}, p={p}: Sylow II containment failed"

        # Sanity check Sylow III
        assert len(syl_p) % p == 1 and m % len(syl_p) == 0

        # Part (b)(ii): existence of subgroup of order p^d for every 0 <= d <= a
        for d in range(a + 1):
            assert len(by_order[p ** d]) >= 1, f"{name}, p={p}, d={d}: (b)(ii) failed"

        # Part (b)(i): every subgroup H of order p^{d-1} (1 <= d <= a) has index p in some subgroup K
        for d in range(1, a + 1):
            for H in by_order[p ** (d - 1)]:
                super_p = [K for K in by_order[p ** d] if H.issubset(K)]
                assert len(super_p) >= 1, f"{name}, p={p}, d={d}: (b)(i) failed"
                # Also verify H is normal in every such K (so K <= N(H))
                NH = normaliser(H, n, table, inv)
                for K in super_p:
                    assert K.issubset(NH), f"{name}: index-p subgroup not normal in p-group K"

        # Part (b)(iii): for EVERY p-subgroup H, check orbit decomposition of H on G/H and congruence
        for H in p_subs:
            NH = normaliser(H, n, table, inv)
            idx_G_H = n // len(H)
            idx_N_H = len(NH) // len(H)
            orbits = orbits_H_on_G_mod_H(H, n, table)
            fixed_count = sum(1 for o in orbits if len(o) == 1)
            for o in orbits:
                assert len(o) == 1 or len(o) % p == 0
                assert len(H) % len(o) == 0
            assert fixed_count == idx_N_H, f"{name}, p={p}: |(G/H)^H| != |N(H):H|"
            assert sum(len(o) for o in orbits) == idx_G_H
            assert (idx_G_H - idx_N_H) % p == 0, f"{name}, p={p}: (b)(iii) congruence failed"

    print(
        f"Verified {name:16s} (|G|={n:2d}, #subgroups={len(subs):3d}, primes={dict(pf)}): "
        "Sylow I, II, III, (b)(i)-(iii) ALL OK"
    )


def verify_part_c_counterexamples():
    # 1. Primary counterexample for any prime p: G = C_p x C_p
    for p in (2, 3, 5, 7):
        elems = [(a, b) for a in range(p) for b in range(p)]
        mul = lambda x, y: ((x[0] + y[0]) % p, (x[1] + y[1]) % p)
        n, table, inv, id_idx = build_group_table(elems, mul, (0, 0))
        idx_of = {e: i for i, e in enumerate(elems)}
        H1 = frozenset(idx_of[(a, 0)] for a in range(p))
        H2 = frozenset(idx_of[(0, b)] for b in range(p))
        assert len(H1) == p and len(H2) == p and p < p * p
        assert H1 != H2
        conjs_H1 = {conjugate_sub(g, H1, table, inv) for g in range(n)}
        assert conjs_H1 == {H1} and H2 not in conjs_H1
        print(f"Part (c) verified for C_{p} x C_{p}: |H1|=|H2|={p} < {p*p}, not conjugate")

    # 2. Non-abelian non-p-group counterexample: S_4, p = 2
    s4_elems = list(permutations(range(4)))
    s4_id = (0, 1, 2, 3)
    n, table, inv, id_idx = build_group_table(s4_elems, perm_mul, s4_id)
    idx_of = {e: i for i, e in enumerate(s4_elems)}
    H_trans = frozenset([idx_of[s4_id], idx_of[(1, 0, 2, 3)]])  # <(1 2)>
    H_dbl = frozenset([idx_of[s4_id], idx_of[(1, 0, 3, 2)]])    # <(1 2)(3 4)>
    assert len(H_trans) == 2 and len(H_dbl) == 2
    conjs = {conjugate_sub(g, H_trans, table, inv) for g in range(n)}
    assert H_dbl not in conjs
    print("Part (c) verified for S_4 (p=2): <(1 2)> and <(1 2)(3 4)> have order 2 < 8, not conjugate")

    # 3. Non-abelian non-p-group counterexample for p = 3: S_6 (order 720, 3^2 = 9 | 720)
    # Check directly without enumerating all of S_6: any conjugate of a 3-cycle is a 3-cycle
    s6_elems = list(permutations(range(6)))
    sigma = (1, 2, 0, 3, 4, 5)  # (1 2 3)
    tau = (1, 2, 0, 4, 5, 3)    # (1 2 3)(4 5 6)
    e6 = (0, 1, 2, 3, 4, 5)
    H_sig = {e6, sigma, perm_mul(sigma, sigma)}
    H_tau = {e6, tau, perm_mul(tau, tau)}
    assert len(H_sig) == 3 and len(H_tau) == 3
    for g in s6_elems:
        gi = perm_inv(g)
        conj = {perm_mul(perm_mul(g, h), gi) for h in H_sig}
        assert conj != H_tau
    print("Part (c) verified for S_6 (p=3): <(1 2 3)> and <(1 2 3)(4 5 6)> have order 3 < 9, not conjugate")


def main():
    # Suite of finite groups
    # 1. C_2 x C_2 (order 4)
    verify_group(
        "C_2 x C_2",
        [(a, b) for a in range(2) for b in range(2)],
        lambda x, y: ((x[0] + y[0]) % 2, (x[1] + y[1]) % 2),
        (0, 0),
    )

    # 2. S_3 (order 6)
    verify_group("S_3", list(permutations(range(3))), perm_mul, (0, 1, 2))

    # 3. D_8 (order 8)
    verify_group(
        "D_8",
        [(k, f) for k in range(4) for f in range(2)],
        lambda x, y: ((x[0] + (y[0] if x[1] == 0 else -y[0])) % 4, x[1] ^ y[1]),
        (0, 0),
    )

    # 4. Q_8 (order 8): (k, f) = i^k j^f with i^4=1, j^2=i^2, ji=i^3 j
    verify_group(
        "Q_8",
        [(k, f) for k in range(4) for f in range(2)],
        lambda x, y: (
            (x[0] + (y[0] if x[1] == 0 else -y[0]) + (2 if (x[1] == 1 and y[1] == 1) else 0)) % 4,
            x[1] ^ y[1],
        ),
        (0, 0),
    )

    # 5. C_3 x C_3 (order 9)
    verify_group(
        "C_3 x C_3",
        [(a, b) for a in range(3) for b in range(3)],
        lambda x, y: ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3),
        (0, 0),
    )

    # 6. A_4 (order 12)
    verify_group(
        "A_4",
        [p for p in permutations(range(4)) if perm_sign(p) == 1],
        perm_mul,
        (0, 1, 2, 3),
    )

    # 7. D_12 (order 12)
    verify_group(
        "D_12",
        [(k, f) for k in range(6) for f in range(2)],
        lambda x, y: ((x[0] + (y[0] if x[1] == 0 else -y[0])) % 6, x[1] ^ y[1]),
        (0, 0),
    )

    # 8. Dic_3 (order 12)
    verify_group(
        "Dic_3",
        [(k, f) for k in range(6) for f in range(2)],
        lambda x, y: (
            (x[0] + (y[0] if x[1] == 0 else -y[0]) + (3 if (x[1] == 1 and y[1] == 1) else 0)) % 6,
            x[1] ^ y[1],
        ),
        (0, 0),
    )

    # 9. S_3 x C_3 (order 18)
    s3 = list(permutations(range(3)))
    verify_group(
        "S_3 x C_3",
        [(p, c) for p in s3 for c in range(3)],
        lambda x, y: (perm_mul(x[0], y[0]), (x[1] + y[1]) % 3),
        ((0, 1, 2), 0),
    )

    # 10. S_4 (order 24)
    verify_group("S_4", list(permutations(range(4))), perm_mul, (0, 1, 2, 3))

    # 11. S_3 x S_3 (order 36)
    verify_group(
        "S_3 x S_3",
        [(p, q) for p in s3 for q in s3],
        lambda x, y: (perm_mul(x[0], y[0]), perm_mul(x[1], y[1])),
        ((0, 1, 2), (0, 1, 2)),
    )

    # 12. A_5 (order 60, non-abelian simple group)
    verify_group(
        "A_5",
        [p for p in permutations(range(5)) if perm_sign(p) == 1],
        perm_mul,
        (0, 1, 2, 3, 4),
    )

    verify_part_c_counterexamples()
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
