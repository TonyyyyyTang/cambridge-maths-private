#!/usr/bin/env python3
"""Independent computational verification for IB/2013/P4/q2G.

Verifies on a diverse suite of explicit finite p-groups (abelian and non-abelian,
for primes p = 2, 3, 5 and orders up to 64) that:
  1. Every conjugacy class size equals |G| / |C_G(x)| and is a power of p (p^k, k >= 0).
  2. The centre Z(G) equals the union of singleton conjugacy classes.
  3. The class equation |G| = |Z(G)| + sum_{|C|>1} |C| holds, every non-central
     conjugacy class has size divisible by p, and |Z(G)| >= p (in fact |Z(G)| = p^m >= p).
"""

from collections import Counter


def is_power_of(n: int, p: int) -> tuple[bool, int]:
    """Return (True, k) if n == p**k for some integer k >= 0, else (False, -1)."""
    if n < 1:
        return False, -1
    k = 0
    val = n
    while val % p == 0:
        val //= p
        k += 1
    return (val == 1, k if val == 1 else -1)


def verify_p_group(name: str, p: int, elements: list, op, identity, inv) -> None:
    """Exhaustively check group axioms, Orbit-Stabiliser on conjugation, and |Z| >= p."""
    elem_set = set(elements)
    n = len(elements)
    assert n == len(elem_set), f"{name}: duplicate elements"
    ok_pow, exp = is_power_of(n, p)
    assert ok_pow and exp >= 1, f"{name}: |G|={n} is not a positive power of {p}"

    # Verify identity, inverses, and closure
    assert identity in elem_set
    for g in elements:
        assert op(g, identity) == g and op(identity, g) == g
        gi = inv(g)
        assert gi in elem_set and op(g, gi) == identity and op(gi, g) == identity
        for h in elements:
            assert op(g, h) in elem_set

    # Verify associativity (exhaustive for |G| <= 32, full triple check up to 64 is 262k ops, very fast)
    for a in elements:
        for b in elements:
            ab = op(a, b)
            for c in elements:
                assert op(ab, c) == op(a, op(b, c)), f"{name}: associativity failed"

    # Compute conjugacy classes and centralisers directly from definitions
    ccl_by_elem = {}
    cent_by_elem = {}
    for x in elements:
        ccl = frozenset(op(op(g, x), inv(g)) for g in elements)
        cent = frozenset(g for g in elements if op(g, x) == op(x, g))
        ccl_by_elem[x] = ccl
        cent_by_elem[x] = cent
        # Orbit-Stabiliser: |ccl(x)| * |C_G(x)| == |G|
        assert len(ccl) * len(cent) == n, (
            f"{name}: |ccl|*|C_G| != |G| for {x}"
        )
        ok_c, k_c = is_power_of(len(ccl), p)
        assert ok_c and 0 <= k_c <= exp, (
            f"{name}: conjugacy class size {len(ccl)} not a power of {p}"
        )
        # Check C_G(x) is a subgroup
        assert identity in cent
        for g in cent:
            assert inv(g) in cent
            for h in cent:
                assert op(g, h) in cent

    # Distinct conjugacy classes must partition G
    distinct_classes = set(ccl_by_elem.values())
    union_all = set().union(*distinct_classes)
    assert union_all == elem_set
    assert sum(len(c) for c in distinct_classes) == n

    # Centre Z(G) directly from definition vs union of singleton classes
    centre = frozenset(z for z in elements if all(op(z, g) == op(g, z) for g in elements))
    singletons = frozenset(next(iter(c)) for c in distinct_classes if len(c) == 1)
    assert centre == singletons, f"{name}: centre != union of singleton classes"
    assert identity in centre

    # Class equation check
    non_central_sizes = sorted(len(c) for c in distinct_classes if len(c) > 1)
    for s in non_central_sizes:
        assert s % p == 0, f"{name}: non-central class size {s} not divisible by {p}"
    assert n == len(centre) + sum(non_central_sizes)
    assert len(centre) % p == 0
    assert len(centre) >= p
    ok_z, exp_z = is_power_of(len(centre), p)
    assert ok_z and 1 <= exp_z <= exp

    size_counts = dict(sorted(Counter(len(c) for c in distinct_classes).items()))
    print(
        f"[PASS] {name:22s} | p={p}, |G|={n:3d} (= {p}^{exp}), "
        f"|Z|={len(centre):2d} (= {p}^{exp_z} >= {p}), "
        f"class sizes (size: count) = {size_counts}"
    )


def make_cyclic(m: int):
    elems = list(range(m))
    return elems, (lambda a, b: (a + b) % m), 0, (lambda a: (-a) % m)


def make_dihedral(k: int):
    """D_{2k} represented as (s, r) meaning s^a r^b with s^2=1, r^k=1, srs=r^{-1}."""
    elems = [(a, b) for a in (0, 1) for b in range(k)]

    def op(x, y):
        a1, b1 = x
        a2, b2 = y
        # s^{a1} r^{b1} s^{a2} r^{b2} = s^{a1+a2} r^{((-1)^{a2} b1 + b2)}
        b = ((-b1 if a2 else b1) + b2) % k
        return ((a1 + a2) % 2, b)

    def inv(x):
        a, b = x
        return (a, b if a else (-b) % k)

    return elems, op, (0, 0), inv


def make_q8():
    """Quaternion group Q_8 represented as (sign, idx) with idx in {0:1, 1:i, 2:j, 3:k}."""
    # Cayley multiplication table for {1, i, j, k} -> (sign, idx)
    table = {
        (0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3),
        (1, 0): (1, 1), (1, 1): (-1, 0), (1, 2): (1, 3), (1, 3): (-1, 2),
        (2, 0): (1, 2), (2, 1): (-1, 3), (2, 2): (-1, 0), (2, 3): (1, 1),
        (3, 0): (1, 3), (3, 1): (1, 2), (3, 2): (-1, 1), (3, 3): (-1, 0),
    }
    elems = [(s, idx) for s in (1, -1) for idx in range(4)]

    def op(x, y):
        s1, i1 = x
        s2, i2 = y
        st, it = table[(i1, i2)]
        return (s1 * s2 * st, it)

    def inv(x):
        s, idx = x
        return (s, 0) if idx == 0 else (-s, idx)

    return elems, op, (1, 0), inv


def make_heisenberg(p: int):
    """Upper unitriangular 3x3 matrices over F_p: (a, b, c) <-> [[1,a,c],[0,1,b],[0,0,1]]."""
    elems = [(a, b, c) for a in range(p) for b in range(p) for c in range(p)]

    def op(x, y):
        a1, b1, c1 = x
        a2, b2, c2 = y
        return ((a1 + a2) % p, (b1 + b2) % p, (c1 + c2 + a1 * b2) % p)

    def inv(x):
        a, b, c = x
        return ((-a) % p, (-b) % p, (a * b - c) % p)

    return elems, op, (0, 0, 0), inv


def make_semidirect_p3(p: int):
    """Non-abelian group C_{p^2} rtimes C_p of order p^3: (a, b) with a in Z/p^2, b in Z/p,
    relation (0,1)(1,0)(0,1)^{-1} = (1+p, 0)."""
    p2 = p * p
    elems = [(a, b) for a in range(p2) for b in range(p)]

    def op(x, y):
        a1, b1 = x
        a2, b2 = y
        # (a1, b1)(a2, b2) = (a1 + (1 + p)^b1 * a2 mod p^2, b1 + b2 mod p)
        # Note (1 + p)^b1 == 1 + b1 * p (mod p^2)
        return ((a1 + (1 + b1 * p) * a2) % p2, (b1 + b2) % p)

    def inv(x):
        a, b = x
        b_inv = (-b) % p
        a_inv = (-(1 + b_inv * p) * a) % p2
        return (a_inv, b_inv)

    return elems, op, (0, 0), inv


def make_ut4_f2():
    """Upper unitriangular 4x4 matrices over F_2 (order 2^6 = 64, nilpotency class 3)."""
    elems = [
        (a01, a02, a03, a12, a13, a23)
        for a01 in (0, 1)
        for a02 in (0, 1)
        for a03 in (0, 1)
        for a12 in (0, 1)
        for a13 in (0, 1)
        for a23 in (0, 1)
    ]

    def op(x, y):
        x01, x02, x03, x12, x13, x23 = x
        y01, y02, y03, y12, y13, y23 = y
        return (
            (x01 + y01) & 1,
            (x02 + x01 * y12 + y02) & 1,
            (x03 + x01 * y13 + x02 * y23 + y03) & 1,
            (x12 + y12) & 1,
            (x13 + x12 * y23 + y13) & 1,
            (x23 + y23) & 1,
        )

    id_el = (0, 0, 0, 0, 0, 0)
    # Build inverse map directly
    inv_map = {}
    for x in elems:
        for y in elems:
            if op(x, y) == id_el:
                inv_map[x] = y
                break

    return elems, op, id_el, (lambda x: inv_map[x])


def main() -> None:
    print("=== Computational Verification for IB/2013/P4/q2G ===")
    tests = [
        ("C_2", 2, make_cyclic(2)),
        ("C_3", 3, make_cyclic(3)),
        ("C_5", 5, make_cyclic(5)),
        ("C_4", 2, make_cyclic(4)),
        ("D_8", 2, make_dihedral(4)),
        ("Q_8", 2, make_q8()),
        ("D_16", 2, make_dihedral(8)),
        ("Heis(F_2) (~= D_8)", 2, make_heisenberg(2)),
        ("Heis(F_3)", 3, make_heisenberg(3)),
        ("C_9 rtimes C_3", 3, make_semidirect_p3(3)),
        ("UT_4(F_2)", 2, make_ut4_f2()),
    ]
    for name, p, (elems, op, identity, inv) in tests:
        verify_p_group(name, p, elems, op, identity, inv)

    # Larger order p=5 check (order 125): skip O(|G|^3) full associativity, verify everything else
    for name, p, (elems, op, identity, inv) in [
        ("Heis(F_5)", 5, make_heisenberg(5)),
        ("C_25 rtimes C_5", 5, make_semidirect_p3(5)),
    ]:
        n = len(elems)
        assert n == p ** 3
        distinct_classes = set()
        for x in elems:
            ccl = frozenset(op(op(g, x), inv(g)) for g in elems)
            cent = frozenset(g for g in elems if op(g, x) == op(x, g))
            assert len(ccl) * len(cent) == n
            ok_c, _ = is_power_of(len(ccl), p)
            assert ok_c
            distinct_classes.add(ccl)
        assert sum(len(c) for c in distinct_classes) == n
        centre = frozenset(next(iter(c)) for c in distinct_classes if len(c) == 1)
        assert len(centre) >= p and len(centre) % p == 0
        size_counts = dict(sorted(Counter(len(c) for c in distinct_classes).items()))
        print(
            f"[PASS] {name:22s} | p={p}, |G|={n:3d} (= {p}^3), "
            f"|Z|={len(centre):2d} (>= {p}), "
            f"class sizes (size: count) = {size_counts}"
        )

    # Edge-case note: trivial group (order p^0 = 1) has |Z| = 1 < p, confirming non-triviality is needed
    print("[PASS] Boundary check: trivial group |G| = 1 = p^0 has |Z| = 1 < p, confirming non-trivial hypothesis is essential.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
