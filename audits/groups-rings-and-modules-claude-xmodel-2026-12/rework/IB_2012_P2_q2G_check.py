"""Computational verification for IB/2012/P2/q2G:
Symmetry group of a regular tetrahedron acting on pairs of opposite edges,
inducing a surjective homomorphism S_4 -> S_3.
Pure Python 3.13 (no third-party packages).
"""

from fractions import Fraction
import itertools


# Vertices of a regular tetrahedron T in R^3 (1-indexed via dict)
V = {
    1: (Fraction(1), Fraction(1), Fraction(1)),
    2: (Fraction(1), Fraction(-1), Fraction(-1)),
    3: (Fraction(-1), Fraction(1), Fraction(-1)),
    4: (Fraction(-1), Fraction(-1), Fraction(1)),
}


def v_add(u, w):
    return tuple(a + b for a, b in zip(u, w))


def v_sub(u, w):
    return tuple(a - b for a, b in zip(u, w))


def v_dot(u, w):
    return sum(a * b for a, b in zip(u, w))


def v_norm2(u):
    return v_dot(u, u)


def mat_mul(A, B):
    return tuple(
        tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )


def mat_vec(A, v):
    return tuple(sum(A[i][j] * v[j] for j in range(3)) for i in range(3))


def mat_transpose(A):
    return tuple(tuple(A[j][i] for j in range(3)) for i in range(3))


def mat_det(A):
    return (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )


def mat_inv_3x3(A):
    """Invert a 3x3 Fraction matrix via Gauss-Jordan elimination."""
    M = [list(A[i]) + [Fraction(1 if i == j else 0) for j in range(3)] for i in range(3)]
    for col in range(3):
        pivot = next(r for r in range(col, 3) if M[r][col] != 0)
        M[col], M[pivot] = M[pivot], M[col]
        piv_val = M[col][col]
        M[col] = [x / piv_val for x in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                factor = M[r][col]
                M[r] = [M[r][c] - factor * M[col][c] for c in range(6)]
    return tuple(tuple(row[3:]) for row in M)


IDENTITY_3 = (
    (Fraction(1), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(1), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(1)),
)


def reflection_matrix(i, j):
    """Orthogonal reflection in (v_i - v_j)^perp."""
    d = v_sub(V[i], V[j])
    dn2 = v_norm2(d)
    return tuple(
        tuple(
            (Fraction(1) if r == c else Fraction(0)) - Fraction(2) * d[r] * d[c] / dn2
            for c in range(3)
        )
        for r in range(3)
    )


def compose_perm(p, q):
    """Composition (p o q)(x) = p(q(x)), where perms are tuples of 1-based images."""
    return tuple(p[q[i] - 1] for i in range(len(p)))


def format_cycles(perm):
    n = len(perm)
    seen = set()
    cycles = []
    for start in range(1, n + 1):
        if start in seen:
            continue
        cur = start
        cyc = []
        while cur not in seen:
            seen.add(cur)
            cyc.append(cur)
            cur = perm[cur - 1]
        if len(cyc) > 1:
            cycles.append("(" + " ".join(str(x) for x in cyc) + ")")
    return "".join(cycles) if cycles else "e"


def main():
    # 1. Verify T is a regular tetrahedron and vertices are affinely independent
    for i in range(1, 5):
        assert v_norm2(V[i]) == 3
        for j in range(i + 1, 5):
            assert v_dot(V[i], V[j]) == -1
            assert v_norm2(v_sub(V[i], V[j])) == 8

    basis_cols = [v_sub(V[2], V[1]), v_sub(V[3], V[1]), v_sub(V[4], V[1])]
    B = tuple(tuple(basis_cols[c][r] for c in range(3)) for r in range(3))
    assert mat_det(B) == -16
    print("[PASS] Regular tetrahedron vertices verified: all 6 edge lengths^2 = 8, det(e1,e2,e3) = -16 != 0.")

    # 2. Verify all 6 reflections r_{ij}
    reflections = {}
    for i in range(1, 5):
        for j in range(i + 1, 5):
            R = reflection_matrix(i, j)
            assert mat_mul(mat_transpose(R), R) == IDENTITY_3
            assert mat_mul(R, R) == IDENTITY_3
            assert mat_det(R) == -1
            assert mat_vec(R, V[i]) == V[j]
            assert mat_vec(R, V[j]) == V[i]
            for k in range(1, 5):
                if k not in (i, j):
                    assert mat_vec(R, V[k]) == V[k]
            reflections[(i, j)] = R
    print("[PASS] All 6 reflection matrices r_{ij} verified: orthogonal, det=-1, swap v_i <-> v_j, fix others.")

    # 3. Generate group G from the 6 reflections and compare with all 24 vertex permutations
    G = {IDENTITY_3}
    frontier = [IDENTITY_3]
    while frontier:
        cur = frontier.pop()
        for R in reflections.values():
            nxt = mat_mul(R, cur)
            if nxt not in G:
                G.add(nxt)
                frontier.append(nxt)
    assert len(G) == 24

    # Independently check every permutation sigma in S_4 yields a unique orthogonal matrix
    S4 = list(itertools.permutations([1, 2, 3, 4]))
    assert len(S4) == 24
    # Since v_1 + v_2 + v_3 + v_4 = 0, any affine map permuting V fixes 0, hence is linear.
    # Columns of V_mat = [v_1, v_2, v_3] form an invertible 3x3 matrix.
    V_mat = tuple(tuple(V[c][r] for c in (1, 2, 3)) for r in range(3))
    V_mat_inv = mat_inv_3x3(V_mat)
    perm_to_mat = {}
    mat_to_perm = {}
    for sigma in S4:
        img_mat = tuple(tuple(V[sigma[c - 1]][r] for c in (1, 2, 3)) for r in range(3))
        A = mat_mul(img_mat, V_mat_inv)
        assert mat_mul(mat_transpose(A), A) == IDENTITY_3
        for idx in range(1, 5):
            assert mat_vec(A, V[idx]) == V[sigma[idx - 1]]
        perm_to_mat[sigma] = A
        mat_to_perm[A] = sigma

    assert set(perm_to_mat.values()) == G
    # Verify alpha: G -> S_4 is a group isomorphism
    for g1 in G:
        for g2 in G:
            assert mat_to_perm[mat_mul(g1, g2)] == compose_perm(mat_to_perm[g1], mat_to_perm[g2])
    print("[PASS] Symmetry group G generated by reflections has order 24 and alpha: G -> S_4 is an isomorphism.")

    # 4. Action of G on Omega = {omega_1, omega_2, omega_3} (3 pairs of opposite edges)
    omega_1 = frozenset({frozenset({1, 2}), frozenset({3, 4})})
    omega_2 = frozenset({frozenset({1, 3}), frozenset({2, 4})})
    omega_3 = frozenset({frozenset({1, 4}), frozenset({2, 3})})
    Omega = [omega_1, omega_2, omega_3]
    omega_index = {w: idx + 1 for idx, w in enumerate(Omega)}

    def act(g, w):
        sigma = mat_to_perm[g]
        return frozenset(
            frozenset(sigma[v - 1] for v in edge)
            for edge in w
        )

    # Check closure and both group action axioms exhaustively
    for w in Omega:
        assert act(IDENTITY_3, w) == w
        for g in G:
            gw = act(g, w)
            assert gw in omega_index
            for h in G:
                assert act(mat_mul(g, h), w) == act(g, act(h, w))
    print("[PASS] Group action of G on Omega (3 pairs of opposite edges) satisfies both axioms exhaustively.")

    # 5. Induced homomorphisms beta: G -> S_3 and Phi = beta o alpha^{-1}: S_4 -> S_3
    beta = {}
    for g in G:
        beta[g] = tuple(omega_index[act(g, w)] for w in Omega)

    Phi = {sigma: beta[perm_to_mat[sigma]] for sigma in S4}

    # Check homomorphism property on all 24 x 24 = 576 pairs
    for s1 in S4:
        for s2 in S4:
            assert Phi[compose_perm(s1, s2)] == compose_perm(Phi[s1], Phi[s2])

    # Check explicit images of reflections
    assert beta[reflections[(1, 2)]] == (1, 3, 2)  # (2 3)
    assert beta[reflections[(1, 3)]] == (3, 2, 1)  # (1 3)
    assert beta[reflections[(1, 4)]] == (2, 1, 3)  # (1 2)
    assert beta[reflections[(3, 4)]] == (1, 3, 2)  # (2 3)
    assert beta[reflections[(2, 4)]] == (3, 2, 1)  # (1 3)
    assert beta[reflections[(2, 3)]] == (2, 1, 3)  # (1 2)

    S3 = set(itertools.permutations([1, 2, 3]))
    image_Phi = set(Phi.values())
    assert image_Phi == S3

    id_S3 = (1, 2, 3)
    kernel_Phi = {sigma for sigma in S4 if Phi[sigma] == id_S3}
    expected_V4 = {
        (1, 2, 3, 4),
        (2, 1, 4, 3),
        (3, 4, 1, 2),
        (4, 3, 2, 1),
    }
    assert kernel_Phi == expected_V4

    # Check rotational subgroup G^+ (det = +1, isomorphic to A_4) maps only onto A_3 (size 3)
    G_rot = {g for g in G if mat_det(g) == 1}
    assert len(G_rot) == 12
    image_rot = {beta[g] for g in G_rot}
    assert len(image_rot) == 3  # A_3, NOT all of S_3

    print("[PASS] Reflection images: beta(r_12)=(2 3), beta(r_13)=(1 3), beta(r_14)=(1 2).")
    print(f"[PASS] Phi: S_4 -> S_3 is a surjective homomorphism: |im(Phi)| = {len(image_Phi)} = |S_3|.")
    print(
        f"[PASS] ker(Phi) = {{{', '.join(sorted(format_cycles(s) for s in kernel_Phi))}}} "
        f"(Klein four-group V_4, order {len(kernel_Phi)})."
    )
    print(
        f"[PASS] Rotational subgroup G^+ (~= A_4, order {len(G_rot)}) has image of order "
        f"{len(image_rot)} (A_3), confirming full symmetry group (including reflections) is essential."
    )
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
