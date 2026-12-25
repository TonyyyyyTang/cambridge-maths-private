#!/usr/bin/env python3
"""Independent computational verification for IB/2006/P2/q2E."""

from collections import Counter, deque
import itertools


def mat_mul(X, Y):
    rows, inner, cols = len(X), len(Y), len(Y[0])
    assert len(X[0]) == inner
    return [
        [sum(X[i][k] * Y[k][j] for k in range(inner)) for j in range(cols)]
        for i in range(rows)
    ]


def det3(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def det2(M):
    return M[0][0] * M[1][1] - M[0][1] * M[1][0]


def euclid_div_int(a, b):
    """Find q, r in Z with a = q*b + r and 0 <= r < |b| (matching well-ordering proof)."""
    assert b != 0
    abs_b = abs(b)
    r = a % abs_b
    q = (a - r) // b
    return q, r


def main():
    # 1. Part (i): Verify Euclidean domain axioms for Z with phi(n) = |n| on [-50, 50]
    for a in range(-50, 51):
        for b in range(-50, 51):
            if b == 0:
                continue
            q, r = euclid_div_int(a, b)
            assert isinstance(q, int) and isinstance(r, int)
            assert a == q * b + r
            assert r == 0 or abs(r) < abs(b)
            # Check Well-Ordering non-emptiness witness k0 = -|a|*sgn(b)
            sgn_b = 1 if b > 0 else -1
            k0 = -abs(a) * sgn_b
            assert a - k0 * b >= 0
            if a != 0:
                assert abs(a) <= abs(a * b)
    # Non-field check: 2 has no inverse in Z
    assert all(2 * k != 1 for k in range(-100, 101))
    print("Part (i): Euclidean axioms for Z on [-50, 50]^2 PASSED")

    # 2. Part (iii): Relation matrix SNF for M = <m1, m2, m3 | 2m3 = 2m2, 4m2 = 0>
    # Columns are relation vectors in Z^3: r1 = (0, -2, 2), r2 = (0, 4, 0)
    A = [
        [0, 0],
        [-2, 4],
        [2, 0],
    ]
    # Unimodular row/column operations:
    # Step 1: swap R1 <-> R3; Step 2: R2 <- R2 + R1
    U = [
        [0, 0, 1],
        [0, 1, 1],
        [1, 0, 0],
    ]
    U_inv = [
        [0, 0, 1],
        [-1, 1, 0],
        [1, 0, 0],
    ]
    V = [[1, 0], [0, 1]]
    I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    S = [
        [2, 0],
        [0, 4],
        [0, 0],
    ]
    assert det3(U) in (-1, 1) and det2(V) in (-1, 1)
    assert mat_mul(U, U_inv) == I3 and mat_mul(U_inv, U) == I3
    assert mat_mul(mat_mul(U, A), V) == S
    print(f"Part (iii): SNF check U * A * V = [[2,0],[0,4],[0,0]] (det U = {det3(U)}) PASSED")

    # 3. Direct finite enumeration of torsion submodule T = <m2, m3 | 2m3 - 2m2 = 0, 4m2 = 0>
    # First note 4*m2 = 0 and 4*m3 = 2*(2m3 - 2m2) + 4m2 = 0, so 4*Z^2 subset K_T.
    r1_T = (-2, 2)
    r2_T = (4, 0)
    assert (2 * r1_T[0] + r2_T[0], 2 * r1_T[1] + r2_T[1]) == (0, 4)

    # Work inside (Z/4Z)^2 and generate K_T / 4Z^2
    mod = 4
    K_mod = {(0, 0)}
    q = deque([(0, 0)])
    gens_T = [(-2 % mod, 2 % mod), (4 % mod, 0 % mod)]
    while q:
        cur = q.popleft()
        for g in gens_T:
            nxt = ((cur[0] + g[0]) % mod, (cur[1] + g[1]) % mod)
            if nxt not in K_mod:
                K_mod.add(nxt)
                q.append(nxt)

    assert len(K_mod) == 2
    assert (mod ** 2) // len(K_mod) == 8

    # Compute cosets and exact element orders in T = (Z/4Z)^2 / K_mod
    visited = set()
    coset_reps = []
    coset_id = {}
    for vec in itertools.product(range(mod), repeat=2):
        if vec not in visited:
            cid = len(coset_reps)
            coset_reps.append(vec)
            for k in K_mod:
                el = ((vec[0] + k[0]) % mod, (vec[1] + k[1]) % mod)
                visited.add(el)
                coset_id[el] = cid

    assert len(coset_reps) == 8
    zero_cid = coset_id[(0, 0)]
    orders = Counter()
    for cid, rep in enumerate(coset_reps):
        cur = (0, 0)
        for n in range(1, 9):
            cur = ((cur[0] + rep[0]) % mod, (cur[1] + rep[1]) % mod)
            if coset_id[cur] == zero_cid:
                orders[n] += 1
                break

    expected_Z2xZ4 = Counter()
    for x, y in itertools.product(range(2), range(4)):
        for n in range(1, 9):
            if (n * x) % 2 == 0 and (n * y) % 4 == 0:
                expected_Z2xZ4[n] += 1
                break

    print(f"Torsion submodule |T| = {len(coset_reps)}, order histogram: {dict(sorted(orders.items()))}")
    assert orders == expected_Z2xZ4
    assert orders == Counter({1: 1, 2: 3, 4: 4})
    print("Torsion structure T ~= Z/2Z (+) Z/4Z PASSED")

    # 4. Verify explicit isomorphism psi: Z^3 -> Z (+) Z/2Z (+) Z/4Z on [-10, 10]^3
    # psi(a, b, c) = (a, c mod 2, (b + c) mod 4)
    def psi(a, b, c):
        return (a, c % 2, (b + c) % 4)

    assert psi(0, -2, 2) == (0, 0, 0)
    assert psi(0, 4, 0) == (0, 0, 0)

    for a, b, c in itertools.product(range(-10, 11), repeat=3):
        in_ker = psi(a, b, c) == (0, 0, 0)
        # (a, b, c) = s*(0, -2, 2) + t*(0, 4, 0) <=> a == 0, c == 2s, b == -2s + 4t
        in_K = (a == 0) and (c % 2 == 0) and ((b + c) % 4 == 0)
        assert in_ker == in_K
        if in_K:
            s = c // 2
            t = (b + c) // 4
            assert (0, -2 * s + 4 * t, 2 * s) == (a, b, c)

    # Check surjectivity on [-10, 10] x Z/2Z x Z/4Z
    for x in range(-10, 11):
        for y in range(2):
            for z in range(4):
                assert psi(x, z - y, y) == (x, y, z)

    # Check exact orders of m2, m3, m3 - m2 in M via psi
    def order_in_M(vec):
        for n in range(1, 9):
            if psi(n * vec[0], n * vec[1], n * vec[2]) == (0, 0, 0):
                return n
        return None

    assert order_in_M((0, 1, 0)) == 4       # m2 has order 4
    assert order_in_M((0, 0, 1)) == 4       # m3 has order 4
    assert order_in_M((0, -1, 1)) == 2      # m3 - m2 has order 2
    assert order_in_M((1, 0, 0)) is None    # m1 has infinite order

    print("Explicit isomorphism Z^3 / K ~= Z (+) Z/2Z (+) Z/4Z on [-10,10]^3 PASSED")
    print("Element orders verified: ord(m2)=4, ord(m3)=4, ord(m3-m2)=2, ord(m1)=inf")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
