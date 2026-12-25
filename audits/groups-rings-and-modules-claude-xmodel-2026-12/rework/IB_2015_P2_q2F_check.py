#!/usr/bin/env python3
"""
Computational verification for IB/2015/P2/q2F:
Verify four (and all five) non-isomorphic groups of order 12, their group axioms,
abelianness, element order distributions, centres, and pairwise non-isomorphism.
"""

from collections import Counter
from itertools import permutations


def check_group_axioms(name, elements, mul, identity):
    elem_set = set(elements)
    n = len(elements)
    assert len(elem_set) == n, f"{name}: duplicate elements"
    assert identity in elem_set, f"{name}: identity not in elements"

    # Closure and identity
    for a in elements:
        assert mul(identity, a) == a, f"{name}: left identity failed for {a}"
        assert mul(a, identity) == a, f"{name}: right identity failed for {a}"
        for b in elements:
            assert mul(a, b) in elem_set, f"{name}: closure failed for {a}, {b}"

    # Associativity
    for a in elements:
        for b in elements:
            ab = mul(a, b)
            for c in elements:
                assert mul(ab, c) == mul(a, mul(b, c)), (
                    f"{name}: associativity failed for {a}, {b}, {c}"
                )

    # Inverses
    for a in elements:
        invs = [b for b in elements if mul(a, b) == identity and mul(b, a) == identity]
        assert len(invs) == 1, f"{name}: inverse failed for {a}"


def element_order(a, mul, identity):
    cur = a
    k = 1
    while cur != identity:
        cur = mul(cur, a)
        k += 1
    return k


def analyze_group(name, elements, mul, identity):
    check_group_axioms(name, elements, mul, identity)
    n = len(elements)
    assert n == 12, f"{name}: expected order 12, got {n}"

    abelian = all(mul(a, b) == mul(b, a) for a in elements for b in elements)
    center = [z for z in elements if all(mul(z, x) == mul(x, z) for x in elements)]
    orders = Counter(element_order(a, mul, identity) for a in elements)
    return {
        "name": name,
        "order": n,
        "abelian": abelian,
        "center_size": len(center),
        "order_counts": dict(sorted(orders.items())),
    }


def perm_compose(p, q):
    """Right-to-left composition (p o q)(i) = p[q[i]] on 0..3."""
    return tuple(p[q[i]] for i in range(len(p)))


def perm_sign(p):
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return 1 if inv % 2 == 0 else -1


def main():
    # 1. C_12 = Z/12Z
    c12_elems = list(range(12))
    c12_mul = lambda a, b: (a + b) % 12
    c12_id = 0

    # 2. C_6 x C_2 = Z/6Z x Z/2Z
    c6c2_elems = [(a, b) for a in range(6) for b in range(2)]
    c6c2_mul = lambda x, y: ((x[0] + y[0]) % 6, (x[1] + y[1]) % 2)
    c6c2_id = (0, 0)

    # 3. D_12 = <r, s | r^6 = s^2 = e, srs = r^{-1}>, elements (k, f) = r^k s^f
    d12_elems = [(k, f) for k in range(6) for f in range(2)]
    d12_mul = lambda x, y: (
        (x[0] + (y[0] if x[1] == 0 else -y[0])) % 6,
        x[1] ^ y[1],
    )
    d12_id = (0, 0)

    # 4. A_4: even permutations on {0, 1, 2, 3} (representing {1, 2, 3, 4})
    a4_elems = [p for p in permutations(range(4)) if perm_sign(p) == 1]
    a4_mul = perm_compose
    a4_id = (0, 1, 2, 3)

    # Bonus 5th group of order 12: Dic_3 = <a, b | a^6 = e, b^2 = a^3, bab^{-1} = a^{-1}>
    # Elements (k, f) = a^k b^f, k in 0..5, f in 0..1
    dic3_elems = [(k, f) for k in range(6) for f in range(2)]
    dic3_mul = lambda x, y: (
        (x[0] + (y[0] if x[1] == 0 else -y[0]) + (3 if (x[1] == 1 and y[1] == 1) else 0)) % 6,
        x[1] ^ y[1],
    )
    dic3_id = (0, 0)

    four_groups = [
        ("C_12", c12_elems, c12_mul, c12_id),
        ("C_6 x C_2", c6c2_elems, c6c2_mul, c6c2_id),
        ("D_12", d12_elems, d12_mul, d12_id),
        ("A_4", a4_elems, a4_mul, a4_id),
    ]
    all_five = four_groups + [("Dic_3", dic3_elems, dic3_mul, dic3_id)]

    results = [analyze_group(*g) for g in all_five]
    for r in results:
        print(
            f"{r['name']:10s} | order={r['order']} | abelian={str(r['abelian']):5s} "
            f"| |Z(G)|={r['center_size']} | element orders={r['order_counts']}"
        )

    # Verify exact expected invariants for the 4 chosen groups
    r_c12, r_c6c2, r_d12, r_a4, r_dic3 = results
    assert r_c12["abelian"] is True and r_c12["order_counts"] == {1: 1, 2: 1, 3: 2, 4: 2, 6: 2, 12: 4}
    assert r_c6c2["abelian"] is True and r_c6c2["order_counts"] == {1: 1, 2: 3, 3: 2, 6: 6}
    assert r_d12["abelian"] is False and r_d12["order_counts"] == {1: 1, 2: 7, 3: 2, 6: 2}
    assert r_a4["abelian"] is False and r_a4["order_counts"] == {1: 1, 2: 3, 3: 8}
    assert r_dic3["abelian"] is False and r_dic3["order_counts"] == {1: 1, 2: 1, 3: 2, 4: 6, 6: 2}

    # Verify all 5 have distinct element-order distributions (hence pairwise non-isomorphic)
    order_sigs = [tuple(r["order_counts"].items()) for r in results]
    assert len(set(order_sigs)) == 5, "Expected 5 distinct element-order signatures"

    # Verify the explicit non-commuting witnesses cited in the written solution:
    # In D_12: r = (1, 0), s = (0, 1); check s*r = r^5*s != r*s
    r_elt, s_elt = (1, 0), (0, 1)
    assert d12_mul(s_elt, r_elt) == (5, 1)
    assert d12_mul(r_elt, s_elt) == (1, 1)
    assert d12_mul(s_elt, r_elt) != d12_mul(r_elt, s_elt)

    # In A_4 (1-indexed -> 0-indexed):
    # (1 2 3) -> 0->1, 1->2, 2->0, 3->3 = (1, 2, 0, 3)
    # (1 2 4) -> 0->1, 1->3, 2->2, 3->0 = (1, 3, 2, 0)
    # (1 3)(2 4) -> (2, 3, 0, 1)
    # (1 4)(2 3) -> (3, 2, 1, 0)
    p123 = (1, 2, 0, 3)
    p124 = (1, 3, 2, 0)
    p13_24 = (2, 3, 0, 1)
    p14_23 = (3, 2, 1, 0)
    assert p123 in a4_elems and p124 in a4_elems
    assert perm_compose(p123, p124) == p13_24
    assert perm_compose(p124, p123) == p14_23
    assert p13_24 != p14_23

    # Verify D_12 is isomorphic to S_3 x C_2 (sanity check on remark)
    s3_elems = list(permutations(range(3)))
    s3c2_elems = [(p, b) for p in s3_elems for b in range(2)]
    s3c2_mul = lambda x, y: (perm_compose(x[0], y[0]), (x[1] + y[1]) % 2)
    s3c2_id = ((0, 1, 2), 0)
    r_s3c2 = analyze_group("S_3 x C_2", s3c2_elems, s3c2_mul, s3c2_id)
    # Explicit isomorphism phi: D_12 -> S_3 x C_2 sending r -> ((1,2,0), 1), s -> ((1,0,2), 0)
    gen_r = ((1, 2, 0), 1)  # order lcm(3, 2) = 6
    gen_s = ((1, 0, 2), 0)  # order 2
    phi = {}
    for k in range(6):
        rk = s3c2_id
        for _ in range(k):
            rk = s3c2_mul(rk, gen_r)
        phi[(k, 0)] = rk
        phi[(k, 1)] = s3c2_mul(rk, gen_s)
    assert len(set(phi.values())) == 12
    for x in d12_elems:
        for y in d12_elems:
            assert phi[d12_mul(x, y)] == s3c2_mul(phi[x], phi[y])

    print("All assertions passed: 4 chosen groups (and all 5 groups of order 12) verified pairwise non-isomorphic, witnesses verified, and D_12 ~= S_3 x C_2 verified.")


if __name__ == "__main__":
    main()
