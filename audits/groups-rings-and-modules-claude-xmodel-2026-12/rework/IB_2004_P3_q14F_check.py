#!/usr/bin/env python3
"""Independent computational verification for IB/2004/P3/q14F."""

from collections import Counter, deque
import itertools
import math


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


def main():
    u = (1, 2, 3)
    v = (2, 3, 1)
    w = (3, 1, 2)
    A = [list(u), list(v), list(w)]

    # 1. Determinant and Smith Normal Form check
    d = det3(A)
    print(f"det(A) = {d}")
    assert d == -18

    P = [
        [1, 0, 0],
        [2, -1, 0],
        [7, -5, 1],
    ]
    P_inv = [
        [1, 0, 0],
        [2, -1, 0],
        [3, -5, 1],
    ]
    B = [
        [1, 2, 3],
        [0, 1, 5],
        [0, 0, 1],
    ]
    B_inv = [
        [1, -2, 7],
        [0, 1, -5],
        [0, 0, 1],
    ]
    I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    D = [[1, 0, 0], [0, 1, 0], [0, 0, 18]]

    assert det3(P) == -1 and det3(P_inv) == -1
    assert det3(B) == 1 and det3(B_inv) == 1
    assert mat_mul(P, P_inv) == I3 and mat_mul(P_inv, P) == I3
    assert mat_mul(B, B_inv) == I3 and mat_mul(B_inv, B) == I3
    assert mat_mul(P, A) == mat_mul(D, B)
    assert mat_mul(mat_mul(P, A), B_inv) == D
    print("Unimodular SNF check: P * A * B_inv = diag(1, 1, 18) PASSED")

    # 2. Verify 18*L subset M explicitly by computing 18 * A^{-1} (integer rows)
    # Row i of X satisfies X[i] * A = 18 * e_i, so X = 18 * A^{-1} = 18 * B_inv * D^{-1} * P
    D_inv_18 = [[18, 0, 0], [0, 18, 0], [0, 0, 1]]
    X = mat_mul(mat_mul(B_inv, D_inv_18), P)
    assert mat_mul(X, A) == [[18, 0, 0], [0, 18, 0], [0, 0, 18]]
    print("18*e_i in M representations (rows of 18*A^{-1}):")
    for idx, row in enumerate(X, 1):
        print(f"  18*e_{idx} = {row[0]}*u + ({row[1]})*v + ({row[2]})*w")

    # 3. Brute-force enumeration of M / 18L inside (Z/18Z)^3
    mod = 18
    gens = [tuple(c % mod for c in vec) for vec in (u, v, w)]
    M_mod = {(0, 0, 0)}
    q = deque([(0, 0, 0)])
    while q:
        cur = q.popleft()
        for g in gens:
            nxt = tuple((cur[i] + g[i]) % mod for i in range(3))
            if nxt not in M_mod:
                M_mod.add(nxt)
                q.append(nxt)

    total = mod ** 3
    assert total % len(M_mod) == 0
    index_L_M = total // len(M_mod)
    print(f"|L/18L| = {total}, |M/18L| = {len(M_mod)}, [L:M] = {index_L_M}")
    assert index_L_M == 18

    # Check phi(x,y,z) = (7x - 5y + z) mod 18 has exact kernel M_mod
    def phi(vec):
        x, y, z = vec
        return (7 * x - 5 * y + z) % 18

    ker_phi = {vec for vec in itertools.product(range(mod), repeat=3) if phi(vec) == 0}
    assert ker_phi == M_mod
    print("Kernel check: ker(phi mod 18) == M/18L PASSED")

    # Enumerate cosets of M/18L in (Z/18Z)^3 and compute element orders directly
    visited = set()
    coset_reps = []
    coset_id = {}
    for vec in itertools.product(range(mod), repeat=3):
        if vec not in visited:
            cid = len(coset_reps)
            coset_reps.append(vec)
            for m in M_mod:
                el = tuple((vec[i] + m[i]) % mod for i in range(3))
                visited.add(el)
                coset_id[el] = cid

    assert len(coset_reps) == 18
    zero_cid = coset_id[(0, 0, 0)]
    orders = Counter()
    for cid, rep in enumerate(coset_reps):
        cur = (0, 0, 0)
        for k in range(1, 19):
            cur = tuple((cur[i] + rep[i]) % mod for i in range(3))
            if coset_id[cur] == zero_cid:
                orders[k] += 1
                break

    expected_C18_orders = Counter(18 // math.gcd(18, r) for r in range(18))
    expected_C3xC6_orders = Counter(
        math.lcm(3 // math.gcd(3, a), 6 // math.gcd(6, b))
        for a in range(3)
        for b in range(6)
    )
    print(f"Element order histogram of L/M: {dict(sorted(orders.items()))}")
    assert orders == expected_C18_orders
    assert orders != expected_C3xC6_orders
    print("Quotient group structure L/M ~= C_18 (distinct from C_3 x C_6) PASSED")

    # Check (0,0,1) + M generates L/M (order 18) and w = -7u + 5v + 18*(0,0,1)
    assert all((0, 0, k % mod) not in M_mod for k in range(1, 18))
    assert (0, 0, 0) in M_mod
    assert tuple(-7 * u[i] + 5 * v[i] + (18 if i == 2 else 0) for i in range(3)) == w
    print("Order of (0,0,1) + M is 18 and w = -7u + 5v + 18*e_3 PASSED")

    # 4. Verify part (iii): N = <u, v> is a direct summand with complement K = Z*(0,0,1)
    C = [list(u), list(v), [0, 0, 1]]
    assert det3(C) == -1
    C_inv = [
        [-3, 2, 7],
        [2, -1, -5],
        [0, 0, 1],
    ]
    # Note: for row vectors, (x,y,z) = (a,b,c) * C  <=>  (a,b,c) = (x,y,z) * C_inv
    assert mat_mul(C, C_inv) == I3 and mat_mul(C_inv, C) == I3
    for x, y, z in itertools.product(range(-5, 6), repeat=3):
        a = -3 * x + 2 * y
        b = 2 * x - y
        c = 7 * x - 5 * y + z
        reconstructed = (
            a * u[0] + b * v[0] + c * 0,
            a * u[1] + b * v[1] + c * 0,
            a * u[2] + b * v[2] + c * 1,
        )
        assert reconstructed == (x, y, z)
    # Also check gcd of 2x2 minors of [u; v]
    m12 = u[0] * v[1] - u[1] * v[0]
    m13 = u[0] * v[2] - u[2] * v[0]
    m23 = u[1] * v[2] - u[2] * v[1]
    assert math.gcd(abs(m12), math.gcd(abs(m13), abs(m23))) == 1
    print(f"2x2 minors of [u; v]: ({m12}, {m13}, {m23}), gcd = 1")
    print("Direct summand check L = N + Z*(0,0,1) over [-5,5]^3 PASSED")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
