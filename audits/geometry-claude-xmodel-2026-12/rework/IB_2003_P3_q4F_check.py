"""Verification script for IB/2003/P3/q4F (blind rework).

Checks:
1. Constructive Cartan-Dieudonne decomposition in R^3 (matching the proof step-for-step):
   every A in O(3) decomposes as a product of k <= 3 plane reflections through the origin.
2. Exhaustive edge cases: I, -I, all 48 signed permutation matrices (cube symmetry group O_h),
   arbitrary plane reflections, rotations with A e_1 = -e_1, and rotoreflections.
3. 200 random orthogonal matrices (100 in SO(3), 100 in O(3) \\ SO(3)).
4. Necessary 3-reflection example T = -I:
   - explicit product R_{e_1} R_{e_2} R_{e_3} = -I,
   - det(-I) = -1 rules out 0 and 2 reflections,
   - tr(R_n) = 1 != -3 = tr(-I) and exact Frobenius distance ||R_n - (-I)||_F = 2*sqrt(2)
     for all 1000 random single reflections, and ||R_1 R_2 - (-I)||_F >= 2 for all 1000 random pairs.
"""

import itertools
import math
import random


I3 = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def norm(u):
    return math.sqrt(dot(u, u))


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def scale(c, u):
    return (c * u[0], c * u[1], c * u[2])


def cross(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def mat_mul(A, B):
    return tuple(
        tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )


def mat_vec(A, v):
    return tuple(sum(A[i][k] * v[k] for k in range(3)) for i in range(3))


def transpose(A):
    return tuple(tuple(A[j][i] for j in range(3)) for i in range(3))


def det3(A):
    return (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )


def trace3(A):
    return A[0][0] + A[1][1] + A[2][2]


def frob_diff(A, B):
    return math.sqrt(sum((A[i][j] - B[i][j]) ** 2 for i in range(3) for j in range(3)))


def reflect_matrix(n):
    nsq = dot(n, n)
    assert nsq > 1e-24
    return tuple(
        tuple((1.0 if i == j else 0.0) - 2.0 * n[i] * n[j] / nsq for j in range(3))
        for i in range(3)
    )


def decompose_o3(A, tol=1e-12):
    """Return normal vectors [n_1, ..., n_k] (k <= 3) with A = R_{n_1} ... R_{n_k}."""
    e = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    T = A
    normals = []

    # Stage 1: fix e_1
    v1 = mat_vec(T, e[0])
    n1 = sub(v1, e[0])
    if norm(n1) > tol:
        R1 = reflect_matrix(n1)
        T = mat_mul(R1, T)
        normals.append(n1)
    assert norm(sub(mat_vec(T, e[0]), e[0])) < 1e-10

    # Stage 2: fix e_2 while fixing e_1
    v2 = mat_vec(T, e[1])
    n2 = sub(v2, e[1])
    if norm(n2) > tol:
        assert abs(dot(n2, e[0])) < 1e-10, "n2 must be orthogonal to e1"
        R2 = reflect_matrix(n2)
        T = mat_mul(R2, T)
        normals.append(n2)
    assert norm(sub(mat_vec(T, e[0]), e[0])) < 1e-10
    assert norm(sub(mat_vec(T, e[1]), e[1])) < 1e-10

    # Stage 3: fix e_3 while fixing e_1, e_2
    v3 = mat_vec(T, e[2])
    if norm(sub(v3, e[2])) > tol:
        # Must be -e_3
        assert norm(sub(v3, scale(-1.0, e[2]))) < 1e-10
        R3 = reflect_matrix(e[2])
        T = mat_mul(R3, T)
        normals.append(e[2])

    assert frob_diff(T, I3) < 1e-10
    return normals


def verify_decomposition(A):
    # Verify A is orthogonal
    assert frob_diff(mat_mul(transpose(A), A), I3) < 1e-10
    normals = decompose_o3(A)
    assert len(normals) <= 3
    prod = I3
    for n in normals:
        R = reflect_matrix(n)
        # Verify R is a genuine reflection: symmetric, R^2 = I, det = -1, tr = 1
        assert frob_diff(R, transpose(R)) < 1e-12
        assert frob_diff(mat_mul(R, R), I3) < 1e-12
        assert abs(det3(R) - (-1.0)) < 1e-12
        assert abs(trace3(R) - 1.0) < 1e-12
        prod = mat_mul(prod, R)
    err = frob_diff(prod, A)
    assert err < 1e-10
    # Determinant parity check
    assert abs(((-1) ** len(normals)) - det3(A)) < 1e-10
    return len(normals), err


def random_o3(rng, target_det):
    cols = [[rng.gauss(0, 1) for _ in range(3)] for _ in range(3)]
    q0 = scale(1.0 / norm(cols[0]), cols[0])
    c1 = sub(cols[1], scale(dot(cols[1], q0), q0))
    q1 = scale(1.0 / norm(c1), c1)
    q2 = cross(q0, q1)
    if target_det < 0:
        q2 = scale(-1.0, q2)
    return tuple(tuple((q0, q1, q2)[j][i] for j in range(3)) for i in range(3))


def test_edge_cases():
    counts = {0: 0, 1: 0, 2: 0, 3: 0}
    max_err = 0.0

    # All 48 signed permutation matrices (includes I, -I, coordinate reflections, rotations)
    for perm in itertools.permutations((0, 1, 2)):
        for signs in itertools.product((-1.0, 1.0), repeat=3):
            A = tuple(
                tuple(signs[j] if i == perm[j] else 0.0 for j in range(3))
                for i in range(3)
            )
            k, err = verify_decomposition(A)
            counts[k] += 1
            max_err = max(max_err, err)

    # Specific non-axis rotoreflection: rotate by pi/3 about z, reflect in z=0
    c, s = math.cos(math.pi / 3.0), math.sin(math.pi / 3.0)
    rotoref = ((c, -s, 0.0), (s, c, 0.0), (0.0, 0.0, -1.0))
    k_rr, err_rr = verify_decomposition(rotoref)
    assert k_rr == 3
    max_err = max(max_err, err_rr)

    # Rotation by pi about (0, 1, 1)/sqrt(2) which sends e1 -> -e1
    u = (0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0))
    # Rotation by pi about u is 2 u u^T - I
    rot_pi = tuple(
        tuple(2.0 * u[i] * u[j] - (1.0 if i == j else 0.0) for j in range(3))
        for i in range(3)
    )
    k_rp, err_rp = verify_decomposition(rot_pi)
    assert k_rp == 2
    max_err = max(max_err, err_rp)

    print(
        f"[PASS] Edge cases (48 signed permutations + rotoreflection + antipodal-e1 rotation): "
        f"48-group counts = {counts}, max reconstruction err = {max_err:.2e}"
    )


def test_random_o3():
    rng = random.Random(200304)
    counts = {0: 0, 1: 0, 2: 0, 3: 0}
    max_err = 0.0
    for target_det in (1, -1):
        for _ in range(100):
            A = random_o3(rng, target_det)
            k, err = verify_decomposition(A)
            counts[k] += 1
            max_err = max(max_err, err)
    assert counts[0] == 0 and counts[1] == 0 and counts[2] == 100 and counts[3] == 100
    print(
        f"[PASS] 200 random O(3) matrices (100 SO(3), 100 O(3)\\SO(3)): "
        f"counts = {counts}, max reconstruction err = {max_err:.2e}"
    )


def test_minus_identity_necessity():
    minus_I = ((-1.0, 0.0, 0.0), (0.0, -1.0, 0.0), (0.0, 0.0, -1.0))
    R1 = reflect_matrix((1.0, 0.0, 0.0))
    R2 = reflect_matrix((0.0, 1.0, 0.0))
    R3 = reflect_matrix((0.0, 0.0, 1.0))
    prod = mat_mul(mat_mul(R1, R2), R3)
    assert frob_diff(prod, minus_I) < 1e-15
    assert abs(det3(minus_I) - (-1.0)) < 1e-15
    assert abs(trace3(minus_I) - (-3.0)) < 1e-15

    rng = random.Random(9999)
    min_dist_1 = float("inf")
    max_dist_1 = 0.0
    min_dist_2 = float("inf")
    for _ in range(1000):
        n1 = tuple(rng.gauss(0, 1) for _ in range(3))
        n2 = tuple(rng.gauss(0, 1) for _ in range(3))
        Ra = reflect_matrix(n1)
        Rb = reflect_matrix(n2)
        d1 = frob_diff(Ra, minus_I)
        d2 = frob_diff(mat_mul(Ra, Rb), minus_I)
        min_dist_1 = min(min_dist_1, d1)
        max_dist_1 = max(max_dist_1, d1)
        min_dist_2 = min(min_dist_2, d2)
        assert abs(det3(mat_mul(Ra, Rb)) - 1.0) < 1e-12
    # Exact analytic values: ||R_n - (-I)||_F == 2*sqrt(2) identically; ||R1 R2 - (-I)||_F >= 2
    assert abs(min_dist_1 - 2.0 * math.sqrt(2.0)) < 1e-12
    assert abs(max_dist_1 - 2.0 * math.sqrt(2.0)) < 1e-12
    assert min_dist_2 >= 2.0 - 1e-12
    print(
        f"[PASS] Example T = -I: R_e1 R_e2 R_e3 == -I; "
        f"||R - (-I)||_F == {min_dist_1:.6f} (exact 2*sqrt(2)); "
        f"min ||R1 R2 - (-I)||_F = {min_dist_2:.6f} (>= 2)"
    )


if __name__ == "__main__":
    test_edge_cases()
    test_random_o3()
    test_minus_identity_necessity()
    print("ALL CHECKS PASSED")
