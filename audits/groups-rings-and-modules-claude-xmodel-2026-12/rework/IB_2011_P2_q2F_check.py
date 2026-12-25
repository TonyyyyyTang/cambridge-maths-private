#!/usr/bin/env python3
"""
Computational verification for IB/2011/P2/q2F (Groups, Rings and Modules).
Pure Python 3.13 (no third-party dependencies).

Constructs Q_8 and D_8 explicitly from their defining relations / geometric action,
verifies group axioms, computes element order distributions, and exhaustively checks
that no bijection Q_8 -> D_8 is a group homomorphism.
"""

from collections import Counter
from itertools import permutations


# ============================================================================
# 1. Explicit construction of Q_8
# ============================================================================
# Represent elements as (sign, basis) where sign in {1, -1}, basis in {'1', 'i', 'j', 'k'}

Q8_BASIS_MUL = {
    ('1', '1'): (1, '1'), ('1', 'i'): (1, 'i'), ('1', 'j'): (1, 'j'), ('1', 'k'): (1, 'k'),
    ('i', '1'): (1, 'i'), ('i', 'i'): (-1, '1'), ('i', 'j'): (1, 'k'), ('i', 'k'): (-1, 'j'),
    ('j', '1'): (1, 'j'), ('j', 'i'): (-1, 'k'), ('j', 'j'): (-1, '1'), ('j', 'k'): (1, 'i'),
    ('k', '1'): (1, 'k'), ('k', 'i'): (1, 'j'), ('k', 'j'): (-1, 'i'), ('k', 'k'): (-1, '1'),
}


def q8_mul(a: tuple[int, str], b: tuple[int, str]) -> tuple[int, str]:
    s, basis = Q8_BASIS_MUL[(a[1], b[1])]
    return (a[0] * b[0] * s, basis)


Q8_ELEMENTS = [(s, b) for b in ('1', 'i', 'j', 'k') for s in (1, -1)]
Q8_ID = (1, '1')


# ============================================================================
# 2. Explicit construction of D_8 as symmetries of the square (subgroup of S_4)
# ============================================================================
# Vertices 0, 1, 2, 3 in cyclic order; permutation p maps vertex v -> p[v].
# Composition (p * q)(v) = p[q[v]].

def perm_mul(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(p[q[v]] for v in range(len(p)))


D8_ID = (0, 1, 2, 3)
R = (1, 2, 3, 0)      # rotation by pi/2
S = (0, 3, 2, 1)      # reflection fixing vertices 0 and 2 (diagonal 0-2)

# Generate D_8 from R and S
D8_ELEMENTS_SET = {D8_ID}
changed = True
while changed:
    changed = False
    for a in list(D8_ELEMENTS_SET):
        for g in (R, S):
            prod = perm_mul(a, g)
            if prod not in D8_ELEMENTS_SET:
                D8_ELEMENTS_SET.add(prod)
                changed = True
D8_ELEMENTS = sorted(D8_ELEMENTS_SET)


# ============================================================================
# 3. Generic group verification and order computation
# ============================================================================

def verify_group(elements, mul, identity, name: str):
    elem_set = set(elements)
    assert len(elements) == len(elem_set) == 8, f"{name} must have 8 distinct elements"
    # Closure & identity
    for a in elements:
        assert mul(a, identity) == a and mul(identity, a) == a
        for b in elements:
            assert mul(a, b) in elem_set
    # Associativity
    for a in elements:
        for b in elements:
            ab = mul(a, b)
            for c in elements:
                assert mul(ab, c) == mul(a, mul(b, c)), f"Associativity failed in {name}"
    # Inverses
    for a in elements:
        invs = [b for b in elements if mul(a, b) == identity and mul(b, a) == identity]
        assert len(invs) == 1, f"Inverse check failed in {name}"


def element_order(g, mul, identity) -> int:
    cur = g
    order = 1
    while cur != identity:
        cur = mul(cur, g)
        order += 1
    return order


def fmt_q8(a: tuple[int, str]) -> str:
    s, b = a
    return b if s == 1 else f"-{b}"


def main():
    verify_group(Q8_ELEMENTS, q8_mul, Q8_ID, "Q_8")
    verify_group(D8_ELEMENTS, perm_mul, D8_ID, "D_8")

    # Verify defining relations of Q_8
    i, j, k = (1, 'i'), (1, 'j'), (1, 'k')
    neg1 = (-1, '1')
    assert q8_mul(i, j) == k
    assert q8_mul(j, i) == (-1, 'k')
    assert q8_mul(i, i) == neg1 and q8_mul(j, j) == neg1 and q8_mul(k, k) == neg1

    # Verify defining relations of D_8: r^4 = s^2 = e, srs = r^-1
    r2 = perm_mul(R, R)
    r3 = perm_mul(r2, R)
    r4 = perm_mul(r3, R)
    assert r4 == D8_ID and perm_mul(S, S) == D8_ID
    assert perm_mul(perm_mul(S, R), S) == r3

    # Verify D_8 consists of all symmetries of the square (preserving adjacency mod 4)
    square_edges = {(0, 1), (1, 0), (1, 2), (2, 1), (2, 3), (3, 2), (3, 0), (0, 3)}
    all_square_syms = {
        p for p in permutations(range(4))
        if all((p[u], p[v]) in square_edges for (u, v) in square_edges)
    }
    assert set(D8_ELEMENTS) == all_square_syms

    # Compute orders
    q8_orders = {fmt_q8(g): element_order(g, q8_mul, Q8_ID) for g in Q8_ELEMENTS}
    d8_orders = {g: element_order(g, perm_mul, D8_ID) for g in D8_ELEMENTS}

    q8_dist = Counter(q8_orders.values())
    d8_dist = Counter(d8_orders.values())

    print("Q_8 element orders:", q8_orders)
    print("Q_8 order distribution:", dict(sorted(q8_dist.items())))
    print("D_8 element orders:", d8_orders)
    print("D_8 order distribution:", dict(sorted(d8_dist.items())))

    assert q8_dist == {1: 1, 2: 1, 4: 6}
    assert d8_dist == {1: 1, 2: 5, 4: 2}
    assert q8_dist != d8_dist

    # Brute-force check over all 8! = 40320 bijections Q_8 -> D_8: none is a homomorphism
    iso_count = 0
    for perm in permutations(D8_ELEMENTS):
        mapping = dict(zip(Q8_ELEMENTS, perm))
        if mapping[Q8_ID] != D8_ID:
            continue
        is_hom = True
        for a in Q8_ELEMENTS:
            for b in Q8_ELEMENTS:
                if mapping[q8_mul(a, b)] != perm_mul(mapping[a], mapping[b]):
                    is_hom = False
                    break
            if not is_hom:
                break
        if is_hom:
            iso_count += 1
    assert iso_count == 0
    print(f"Exhaustive check over all 8! = 40320 bijections Q_8 -> D_8: {iso_count} isomorphisms found.")

    # Extra structural invariant: number of non-normal subgroups
    def count_subgroups(elements, mul, identity):
        subgroups = set()
        # Generate all subgroups by closure of subsets of size <= 3 (all groups of order 8 are 2-generated or 3-generated)
        from itertools import combinations
        for r in range(1, 4):
            for gens in combinations(elements, r):
                sub = {identity} | set(gens)
                ch = True
                while ch:
                    ch = False
                    for x in list(sub):
                        for y in list(sub):
                            xy = mul(x, y)
                            if xy not in sub:
                                sub.add(xy)
                                ch = True
                subgroups.add(frozenset(sub))
        normal = 0
        for H in subgroups:
            if all(
                any(mul(g, h) == mul(h2, g) for h2 in H)
                for g in elements for h in H
            ):
                normal += 1
        return len(subgroups), normal

    q8_sub, q8_norm = count_subgroups(Q8_ELEMENTS, q8_mul, Q8_ID)
    d8_sub, d8_norm = count_subgroups(D8_ELEMENTS, perm_mul, D8_ID)
    print(f"Subgroups: Q_8 has {q8_sub} ({q8_norm} normal); D_8 has {d8_sub} ({d8_norm} normal).")
    assert q8_sub == 6 and q8_norm == 6
    assert d8_sub == 10 and d8_norm == 6

    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
