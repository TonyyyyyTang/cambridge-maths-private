#!/usr/bin/env python3
"""Computational verification for IB/2010/P1/q10H."""

from itertools import product


def compose(p, q):
    """Compose permutations on {0,1,2,3} right-to-left: (p o q)(x) = p(q(x))."""
    return tuple(p[q[i]] for i in range(4))


def invert(p):
    inv = [0] * 4
    for i, v in enumerate(p):
        inv[v] = i
    return tuple(inv)


def power(p, k):
    e = (0, 1, 2, 3)
    res = e
    if k < 0:
        p = invert(p)
        k = -k
    for _ in range(k):
        res = compose(p, res)
    return res


def generate_group(gens):
    e = (0, 1, 2, 3)
    G = {e}
    frontier = [e]
    gens_all = list(gens) + [invert(g) for g in gens]
    while frontier:
        g = frontier.pop()
        for h in gens_all:
            gh = compose(g, h)
            if gh not in G:
                G.add(gh)
                frontier.append(gh)
    return frozenset(G)


def is_subgroup(H, G):
    e = (0, 1, 2, 3)
    if e not in H or not H.issubset(G):
        return False
    for a in H:
        if invert(a) not in H:
            return False
        for b in H:
            if compose(a, b) not in H:
                return False
    return True


def is_normal(H, G):
    if not is_subgroup(H, G):
        return False
    for g in G:
        ginv = invert(g)
        for h in H:
            if compose(compose(g, h), ginv) not in H:
                return False
    return True


def all_subgroups(G):
    # Generate subgroups by closure of subsets up to size 3 (enough for |G|=8)
    elems = list(G)
    subs = set()
    e = (0, 1, 2, 3)
    subs.add(frozenset({e}))
    for a in elems:
        subs.add(generate_group([a]))
    for i in range(len(elems)):
        for j in range(i + 1, len(elems)):
            subs.add(generate_group([elems[i], elems[j]]))
    for i in range(len(elems)):
        for j in range(i + 1, len(elems)):
            for k in range(j + 1, len(elems)):
                subs.add(generate_group([elems[i], elems[j], elems[k]]))
    return sorted(subs, key=lambda H: (len(H), sorted(H)))


def main():
    e = (0, 1, 2, 3)
    # 0-indexed vertices 0,1,2,3 corresponding to 1,2,3,4
    r = (1, 2, 3, 0)  # (1 2 3 4)
    s = (0, 3, 2, 1)  # (2 4)

    # 1. Verify D_8 structure and order 8
    D8 = generate_group([r, s])
    assert len(D8) == 8, f"Expected |D8|=8, got {len(D8)}"
    assert power(r, 4) == e
    assert power(r, 2) != e
    assert power(s, 2) == e
    assert s != e
    assert compose(compose(s, r), invert(s)) == invert(r)

    # Verify canonical form r^i s^j (0 <= i < 4, 0 <= j < 2)
    elem_to_ij = {}
    ij_to_elem = {}
    for i in range(4):
        for j in range(2):
            el = compose(power(r, i), power(s, j))
            assert el not in elem_to_ij, "Duplicate r^i s^j representation"
            elem_to_ij[el] = (i, j)
            ij_to_elem[(i, j)] = el
    assert frozenset(elem_to_ij.keys()) == D8

    # Check multiplication law (r^i s^j)(r^k s^l) = r^{(i + (-1)^j k) mod 4} s^{(j+l) mod 2}
    for (i, j), (k, l) in product(ij_to_elem.keys(), repeat=2):
        lhs = compose(ij_to_elem[(i, j)], ij_to_elem[(k, l)])
        rhs = ij_to_elem[((i + ((-1) ** j) * k) % 4, (j + l) % 2)]
        assert lhs == rhs

    # 2. Verify all subgroups of D8 and normality
    subs = all_subgroups(D8)
    assert len(subs) == 10, f"D8 should have 10 subgroups, found {len(subs)}"
    order2 = [H for H in subs if len(H) == 2]
    normal_order2 = [H for H in order2 if is_normal(H, D8)]
    nonnormal_order2 = [H for H in order2 if not is_normal(H, D8)]
    assert len(order2) == 5
    assert len(normal_order2) == 1
    assert len(nonnormal_order2) == 4
    assert normal_order2[0] == frozenset({e, power(r, 2)})

    # 3. Verify explicit counterexample K <| N <| D8 with K not <| D8
    K = frozenset({e, s})
    N = frozenset({e, power(r, 2), s, compose(power(r, 2), s)})
    assert len(K) == 2 and is_subgroup(K, D8)
    assert len(N) == 4 and is_subgroup(N, D8)
    assert K.issubset(N)

    # Check N is abelian
    for a in N:
        for b in N:
            assert compose(a, b) == compose(b, a)

    # Check K <| N, N <| D8, K not <| D8
    assert is_normal(K, N)
    assert is_normal(N, D8)
    assert not is_normal(K, D8)

    # Check explicit witness r s r^{-1} = r^2 s not in K
    conj = compose(compose(r, s), invert(r))
    r2s = compose(power(r, 2), s)
    assert conj == r2s
    assert conj not in K
    assert conj in N

    # 4. Verify the homomorphism f: D8 -> {+1, -1}, f(r^i s^j) = (-1)^i has ker f = N
    def f(g):
        i, _ = elem_to_ij[g]
        return 1 if i % 2 == 0 else -1

    for a in D8:
        for b in D8:
            assert f(compose(a, b)) == f(a) * f(b)
    ker_f = frozenset(g for g in D8 if f(g) == 1)
    assert ker_f == N
    assert is_normal(ker_f, D8)

    # Also verify phi: N -> {+1, -1}, phi(r^{2a} s^b) = (-1)^a has ker phi = K
    def phi(g):
        i, _ = elem_to_ij[g]
        assert i in (0, 2)
        return 1 if i == 0 else -1

    for a in N:
        for b in N:
            assert phi(compose(a, b)) == phi(a) * phi(b)
    ker_phi = frozenset(g for g in N if phi(g) == 1)
    assert ker_phi == K
    assert is_normal(ker_phi, N)

    # 5. Sanity check Part 1 on all homomorphisms D8 -> D8
    hom_count = 0
    for img_r in D8:
        if power(img_r, 4) != e:
            continue
        for img_s in D8:
            if power(img_s, 2) != e:
                continue
            if compose(compose(img_s, img_r), invert(img_s)) != invert(img_r):
                continue
            # Build map on D8 via canonical form
            hmap = {
                ij_to_elem[(i, j)]: compose(power(img_r, i), power(img_s, j))
                for i in range(4)
                for j in range(2)
            }
            # Verify it is a homomorphism
            assert all(hmap[compose(a, b)] == compose(hmap[a], hmap[b]) for a in D8 for b in D8)
            hom_count += 1
            ker = frozenset(g for g in D8 if hmap[g] == e)
            assert is_normal(ker, D8)

    print("IB_2010_P1_q10H_check.py: ALL CHECKS PASSED")
    print(f"  |D8| = {len(D8)}")
    print(f"  Total subgroups of D8 = {len(subs)}")
    print(f"  Order-2 subgroups = {len(order2)} (normal: {len(normal_order2)}, non-normal: {len(nonnormal_order2)})")
    print(f"  r*s*r^(-1) = {conj} = r^2*s (in N: {conj in N}, in K: {conj in K})")
    print(f"  K <| N: {is_normal(K, N)}, N <| D8: {is_normal(N, D8)}, K <| D8: {is_normal(K, D8)}")
    print(f"  ker(f) == N: {ker_f == N}, ker(phi) == K: {ker_phi == K}")
    print(f"  Checked all {hom_count} endomorphisms of D8: every kernel is normal in D8.")


if __name__ == "__main__":
    main()
