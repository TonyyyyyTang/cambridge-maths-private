#!/usr/bin/env python3
"""Independent pure-Python verification for IB/2003/P3/q14F (Geometry)."""

import math
import random
from collections import deque


# --- Basic 3D vector & matrix helpers ---

def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def norm(u):
    return math.sqrt(dot(u, u))


def unit(u):
    n = norm(u)
    return (u[0] / n, u[1] / n, u[2] / n)


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def add(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def scale(c, u):
    return (c * u[0], c * u[1], c * u[2])


def det3(a, b, c):
    return dot(a, cross(b, c))


def mat_mul(A, B):
    return tuple(
        tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )


def mat_vec(A, v):
    return tuple(sum(A[i][j] * v[j] for j in range(3)) for i in range(3))


def reflection_matrix(n):
    """Householder reflection matrix across hyperplane orthogonal to unit vector n."""
    n = unit(n)
    return tuple(
        tuple((1.0 if i == j else 0.0) - 2.0 * n[i] * n[j] for j in range(3))
        for i in range(3)
    )


def mat_key(M, ndigits=7):
    return tuple(round(M[i][j], ndigits) for i in range(3) for j in range(3))


def vec_key(v, ndigits=7):
    return tuple(round(x, ndigits) for x in v)


def solid_angle_triangle(A, B, C):
    """Exact area of spherical triangle ABC on unit sphere (van Oosterom-Strackee)."""
    num = abs(det3(A, B, C))
    den = 1.0 + dot(A, B) + dot(B, C) + dot(C, A)
    omega = 2.0 * math.atan2(num, den)
    return omega


def spherical_triangle_angles(A, B, C):
    """Interior angles at A, B, C of spherical triangle ABC on S^2."""
    # Tangent plane projection / dihedral angle between planes OAB, OAC
    n_AB = unit(cross(A, B))
    n_BC = unit(cross(B, C))
    n_CA = unit(cross(C, A))
    # Ensure consistent orientation (all inward normals)
    if det3(A, B, C) < 0:
        n_AB, n_BC, n_CA = scale(-1, n_AB), scale(-1, n_BC), scale(-1, n_CA)
    alpha = math.acos(max(-1.0, min(1.0, -dot(n_CA, n_AB))))
    beta = math.acos(max(-1.0, min(1.0, -dot(n_AB, n_BC))))
    gamma = math.acos(max(-1.0, min(1.0, -dot(n_BC, n_CA))))
    return alpha, beta, gamma


def check_gauss_bonnet_and_regular_ngons():
    rng = random.Random(200314)

    # 1. Gauss-Bonnet on 50 random spherical triangles
    max_err_tri = 0.0
    for _ in range(50):
        pts = []
        for _ in range(3):
            v = unit((rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)))
            pts.append(v)
        A, B, C = pts
        if abs(det3(A, B, C)) < 1e-3:
            continue
        alpha, beta, gamma = spherical_triangle_angles(A, B, C)
        gb_area = alpha + beta + gamma - math.pi
        exact_area = solid_angle_triangle(A, B, C)
        max_err_tri = max(max_err_tri, abs(gb_area - exact_area))
    assert max_err_tri < 1e-12, f"Gauss-Bonnet triangle error: {max_err_tri}"

    # 2. Regular spherical n-gons P_r for n in {3,4,5,6,7,10} and various r in (0, pi/2)
    max_err_cot = 0.0
    max_err_area = 0.0
    for n in [3, 4, 5, 6, 7, 10]:
        N = (0.0, 0.0, 1.0)
        for r in [0.001, 0.1, 0.4, 0.8, 1.2, math.pi / 2 - 0.001]:
            verts = [
                (
                    math.sin(r) * math.cos(2.0 * math.pi * k / n),
                    math.sin(r) * math.sin(2.0 * math.pi * k / n),
                    math.cos(r),
                )
                for k in range(n)
            ]
            # Inward normals to edges v_k v_{k+1}
            normals = []
            for k in range(n):
                n_k = unit(cross(verts[k], verts[(k + 1) % n]))
                assert dot(n_k, N) > 0, "Normal should point toward North Pole"
                normals.append(n_k)
            # Convexity check: every vertex lies in closed hemisphere of every edge
            for k in range(n):
                for j in range(n):
                    val = dot(normals[k], verts[j])
                    assert val >= -1e-13, f"Non-convexity detected: {val}"
            # Interior angle at vertex k between incoming and outgoing edge planes
            alpha_geom = math.acos(max(-1.0, min(1.0, -dot(normals[-1], normals[0]))))
            # Check exact formula cot(alpha/2) = cos(r) * tan(pi/n)
            lhs = 1.0 / math.tan(alpha_geom / 2.0)
            rhs = math.cos(r) * math.tan(math.pi / n)
            max_err_cot = max(max_err_cot, abs(lhs - rhs))
            # Check alpha strictly in ((n-2)pi/n, pi)
            assert (n - 2) * math.pi / n < alpha_geom < math.pi
            # Check area formula: sum of solid angles of N v_k v_{k+1} equals n*alpha - (n-2)*pi
            area_sum = sum(solid_angle_triangle(N, verts[k], verts[(k + 1) % n]) for k in range(n))
            area_gb = n * alpha_geom - (n - 2) * math.pi
            max_err_area = max(max_err_area, abs(area_sum - area_gb))

    assert max_err_cot < 1e-11, f"cot formula error: {max_err_cot}"
    assert max_err_area < 1e-11, f"n-gon area error: {max_err_area}"
    print(f"[PASS] Gauss-Bonnet triangles (max err={max_err_tri:.2e})")
    print(f"[PASS] Regular spherical n-gons (cot err={max_err_cot:.2e}, area err={max_err_area:.2e})")


def triangle_normals_from_pqr(p, q, r):
    """Build 3 inward unit normals n1, n2, n3 in R^3 for triangle with angles pi/p, pi/q, pi/r."""
    # Gram matrix G_ij = n_i . n_j has 1 on diagonal and -cos(angle) off diagonal:
    # angle between sides 2,3 is pi/p; between 1,3 is pi/q; between 1,2 is pi/r
    g12 = -math.cos(math.pi / r)
    g13 = -math.cos(math.pi / q)
    g23 = -math.cos(math.pi / p)
    # Cholesky factorization of 3x3 Gram matrix: M = L L^T
    l11 = 1.0
    l21 = g12
    l22 = math.sqrt(1.0 - l21 * l21)
    l31 = g13
    l32 = (g23 - l31 * l21) / l22
    l33_sq = 1.0 - l31 * l31 - l32 * l32
    assert l33_sq > 1e-12, f"Non-positive-definite Gram matrix for ({p},{q},{r})"
    l33 = math.sqrt(l33_sq)
    n1 = (l11, 0.0, 0.0)
    n2 = (l21, l22, 0.0)
    n3 = (l31, l32, l33)
    return n1, n2, n3


def triangle_vertices_from_normals(n1, n2, n3):
    """Vertices A, B, C opposite normals n1, n2, n3 (so A.n1 > 0, A.n2 = A.n3 = 0, etc.)."""
    def vertex_from_two(na, nb, nc):
        v = unit(cross(na, nb))
        if dot(v, nc) < 0:
            v = scale(-1.0, v)
        return v

    A = vertex_from_two(n2, n3, n1)  # angle pi/p
    B = vertex_from_two(n3, n1, n2)  # angle pi/q
    C = vertex_from_two(n1, n2, n3)  # angle pi/r
    return A, B, C


def generate_group(gens, limit=500):
    I = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    seen = {mat_key(I): I}
    queue = deque([I])
    while queue:
        M = queue.popleft()
        for g in gens:
            N = mat_mul(M, g)
            k = mat_key(N)
            if k not in seen:
                seen[k] = N
                queue.append(N)
                if len(seen) > limit:
                    raise RuntimeError("Group exceeded limit")
    return list(seen.values())


def check_all_pqr_and_groups():
    # Enumerate all 2 <= p <= q <= r <= 50 with 1/p + 1/q + 1/r > 1
    found = []
    for p in range(2, 51):
        for q in range(p, 51):
            for r in range(q, 51):
                if 1.0 / p + 1.0 / q + 1.0 / r > 1.0 + 1e-12:
                    found.append((p, q, r))
    expected_finite = [(2, 3, 3), (2, 3, 4), (2, 3, 5)]
    expected_dihedral = [(2, 2, n) for n in range(2, 51)]
    assert sorted(found) == sorted(expected_finite + expected_dihedral)
    print("[PASS] Enumerated (p,q,r) up to 50: exactly (2,2,n) [n>=2], (2,3,3), (2,3,4), (2,3,5)")

    test_cases = [
        (2, 2, 2, 8),
        (2, 2, 3, 12),
        (2, 2, 4, 16),
        (2, 2, 5, 20),
        (2, 2, 7, 28),
        (2, 3, 3, 24),
        (2, 3, 4, 48),
        (2, 3, 5, 120),
    ]
    for p, q, r, expected_order in test_cases:
        n1, n2, n3 = triangle_normals_from_pqr(p, q, r)
        A, B, C = triangle_vertices_from_normals(n1, n2, n3)
        angA, angB, angC = spherical_triangle_angles(A, B, C)
        assert abs(angA - math.pi / p) < 1e-12
        assert abs(angB - math.pi / q) < 1e-12
        assert abs(angC - math.pi / r) < 1e-12
        area = solid_angle_triangle(A, B, C)
        assert abs(4.0 * math.pi / area - expected_order) < 1e-10

        R1, R2, R3 = reflection_matrix(n1), reflection_matrix(n2), reflection_matrix(n3)
        G = generate_group([R1, R2, R3])
        assert len(G) == expected_order, f"({p},{q},{r}): got |G|={len(G)}, expected {expected_order}"

        # Check trivial stabilizer of Delta using an interior test point (centroid)
        # Note: use an asymmetric interior point to detect any non-identity symmetry fixing Delta!
        # Actually check directly which g in G map all 3 vertices into {A,B,C} (i.e. map Delta to Delta)
        tri_centroid = unit(add(add(A, B), C))
        stab_delta = [
            g for g in G
            if dot(mat_vec(g, tri_centroid), n1) > 0
            and dot(mat_vec(g, tri_centroid), n2) > 0
            and dot(mat_vec(g, tri_centroid), n3) > 0
        ]
        assert len(stab_delta) == 1, f"({p},{q},{r}): |Stab_G(Delta)| = {len(stab_delta)}"
        print(f"  (p,q,r)=({p},{q},{r}): area=pi/{round(math.pi/area)}, |G|={len(G)}, |Stab(Delta)|=1")
    print("[PASS] All tested reflection triangle groups match exact orders and trivial stabilizers")


def check_dodecahedron_235():
    n1, n2, n3 = triangle_normals_from_pqr(2, 3, 5)
    A, B, C = triangle_vertices_from_normals(n1, n2, n3)  # angles pi/2, pi/3, pi/5
    R1, R2, R3 = reflection_matrix(n1), reflection_matrix(n2), reflection_matrix(n3)
    G = generate_group([R1, R2, R3])
    assert len(G) == 120

    def orbit(pt):
        d = {}
        for g in G:
            w = mat_vec(g, pt)
            d[vec_key(w)] = w
        return list(d.values())

    orbA = orbit(A)
    orbB = orbit(B)  # 20 vertices of dodecahedron
    orbC = orbit(C)  # 12 face centres of dodecahedron
    assert len(orbA) == 30, f"|G.A|={len(orbA)}"
    assert len(orbB) == 20, f"|G.B|={len(orbB)}"
    assert len(orbC) == 12, f"|G.C|={len(orbC)}"

    # Verify cos(a) = B.C = cot(pi/3) * cot(pi/5)
    cos_a = dot(B, C)
    expected_cos_a = (1.0 / math.tan(math.pi / 3.0)) * (1.0 / math.tan(math.pi / 5.0))
    assert abs(cos_a - expected_cos_a) < 1e-12

    # Check supporting plane / Voronoi inequality: for each c in G.C, max_{v in V} c.v == cos_a,
    # attained at exactly 5 vertices, with strict gap to the other 15 vertices.
    faces = []
    edges_set = set()
    edge_lengths = []
    face_angles = []

    for c in orbC:
        dots = [(dot(c, v), v) for v in orbB]
        on_face = [v for val, v in dots if abs(val - cos_a) < 1e-9]
        strictly_behind = [val for val, v in dots if val < cos_a - 1e-4]
        assert len(on_face) == 5, f"Expected 5 vertices on face, got {len(on_face)}"
        assert len(strictly_behind) == 15, f"Expected 15 strictly behind, got {len(strictly_behind)}"

        # Order the 5 vertices cyclically around axis c
        center = scale(cos_a, c)
        u0 = unit(sub(on_face[0], center))
        u1 = unit(cross(c, u0))
        on_face.sort(key=lambda v: math.atan2(dot(sub(v, center), u1), dot(sub(v, center), u0)))
        faces.append((c, on_face))

        # Check planarity, edge lengths, interior Euclidean angles (should be 108 deg = 3pi/5)
        for i in range(5):
            v_prev = on_face[(i - 1) % 5]
            v_curr = on_face[i]
            v_next = on_face[(i + 1) % 5]
            assert abs(dot(c, v_curr) - cos_a) < 1e-12
            e1 = sub(v_prev, v_curr)
            e2 = sub(v_next, v_curr)
            edge_lengths.append(norm(e2))
            ang = math.acos(max(-1.0, min(1.0, dot(e1, e2) / (norm(e1) * norm(e2)))))
            face_angles.append(ang)
            k1, k2 = vec_key(v_curr), vec_key(v_next)
            edges_set.add(tuple(sorted((k1, k2))))

    assert len(faces) == 12
    assert len(edges_set) == 30, f"Expected 30 edges, got {len(edges_set)}"

    # Check all edge lengths equal 2*sin(c0) = (sqrt(5)-1)/sqrt(3)
    expected_edge = (math.sqrt(5.0) - 1.0) / math.sqrt(3.0)
    max_edge_err = max(abs(L - expected_edge) for L in edge_lengths)
    max_ang_err = max(abs(ang - 3.0 * math.pi / 5.0) for ang in face_angles)
    assert max_edge_err < 1e-12, f"Edge length err: {max_edge_err}"
    assert max_ang_err < 1e-12, f"Pentagon angle err: {max_ang_err}"

    # Check vertex degrees (every vertex has degree 3 and lies on 3 faces)
    deg = {vec_key(v): 0 for v in orbB}
    for k1, k2 in edges_set:
        deg[k1] += 1
        deg[k2] += 1
    assert all(d == 3 for d in deg.values())

    # Check every edge belongs to exactly 2 faces and compute dihedral angles
    edge_to_faces = {}
    for idx, (c, vs) in enumerate(faces):
        for i in range(5):
            e = tuple(sorted((vec_key(vs[i]), vec_key(vs[(i + 1) % 5]))))
            edge_to_faces.setdefault(e, []).append(c)
    dihedral_angles = []
    for e, cs in edge_to_faces.items():
        assert len(cs) == 2
        # Dihedral angle between outward normals c1, c2 is pi - arccos(c1.c2)
        dihedral_angles.append(math.pi - math.acos(dot(cs[0], cs[1])))
    expected_dihedral = math.acos(-1.0 / math.sqrt(5.0))
    max_dih_err = max(abs(d - expected_dihedral) for d in dihedral_angles)
    assert max_dih_err < 1e-12, f"Dihedral err: {max_dih_err}"

    # Check centroid of vertices is 0
    centroid = (0.0, 0.0, 0.0)
    for v in orbB:
        centroid = add(centroid, v)
    assert norm(centroid) < 1e-12

    print(
        f"[PASS] Regular dodecahedron from (2,3,5): V=20, E=30, F=12, "
        f"edge={expected_edge:.6f} (err={max_edge_err:.2e}), "
        f"face_angle=108 deg (err={max_ang_err:.2e}), "
        f"dihedral={math.degrees(expected_dihedral):.4f} deg (err={max_dih_err:.2e}), "
        f"|G|=120"
    )


if __name__ == "__main__":
    check_gauss_bonnet_and_regular_ngons()
    check_all_pqr_and_groups()
    check_dodecahedron_235()
    print("ALL CHECKS PASSED FOR IB/2003/P3/q14F")
