#!/usr/bin/env python3
"""Independent verification for IB/2001/P3/q4B (Gauss-Bonnet on S^2 & dodecahedron)."""

import math
import random
from decimal import Decimal, getcontext

getcontext().prec = 60


def dec_pi() -> Decimal:
    """Compute pi to ~58 digits using Machin's formula."""
    def atan_inv(n: int) -> Decimal:
        x = Decimal(1) / Decimal(n)
        x2 = x * x
        term = x
        total = term
        k = 1
        while True:
            term = -term * x2
            add = term / Decimal(2 * k + 1)
            if abs(add) < Decimal("1e-58"):
                break
            total += add
            k += 1
        return total

    return Decimal(4) * (Decimal(4) * atan_inv(5) - atan_inv(239))


PI = dec_pi()


def dec_atan(x: Decimal) -> Decimal:
    """High-precision atan(x) for real Decimal x using argument reduction."""
    if x < 0:
        return -dec_atan(-x)
    if x > Decimal(1):
        return PI / Decimal(2) - dec_atan(Decimal(1) / x)
    # Reduce via atan(x) = 2 * atan(x / (1 + sqrt(1 + x^2))) until x < 0.1
    scale = 1
    y = x
    while y > Decimal("0.1"):
        y = y / (Decimal(1) + (Decimal(1) + y * y).sqrt())
        scale *= 2
    y2 = y * y
    term = y
    total = term
    k = 1
    while True:
        term = -term * y2
        add = term / Decimal(2 * k + 1)
        if abs(add) < Decimal("1e-58"):
            break
        total += add
        k += 1
    return Decimal(scale) * total


def dec_atan2(y: Decimal, x: Decimal) -> Decimal:
    if x > 0:
        return dec_atan(y / x)
    if x < 0 and y >= 0:
        return dec_atan(y / x) + PI
    if x < 0 and y < 0:
        return dec_atan(y / x) - PI
    if x == 0 and y > 0:
        return PI / Decimal(2)
    if x == 0 and y < 0:
        return -PI / Decimal(2)
    raise ValueError("atan2(0, 0) undefined")


def dec_acos(x: Decimal) -> Decimal:
    """High-precision acos(x) for x in [-1, 1]."""
    one = Decimal(1)
    if x > one:
        x = one
    if x < -one:
        x = -one
    s = (one - x * x).sqrt()
    return dec_atan2(s, x)


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def scale(c, u):
    return (c * u[0], c * u[1], c * u[2])


def norm(u):
    return dot(u, u).sqrt()


def normalize(u):
    n = norm(u)
    return (u[0] / n, u[1] / n, u[2] / n)


def det3(a, b, c):
    return dot(a, cross(b, c))


def spherical_angle(vertex, p1, p2):
    """Angle on unit S^2 at `vertex` between minor great-circle arcs to p1 and p2."""
    # Tangent vector at vertex toward p1 is orthogonal projection of p1 onto vertex^perp
    t1 = normalize(sub(p1, scale(dot(p1, vertex), vertex)))
    t2 = normalize(sub(p2, scale(dot(p2, vertex), vertex)))
    return dec_acos(dot(t1, t2))


def solid_angle_oosterom_strackee(a, b, c):
    """Independent spherical triangle area via van Oosterom-Strackee solid angle formula."""
    num = abs(det3(a, b, c))
    den = Decimal(1) + dot(a, b) + dot(b, c) + dot(c, a)
    return Decimal(2) * dec_atan2(num, den)


def test_random_spherical_triangles():
    """Verify Gauss-Bonnet Area = alpha + beta + gamma - pi against solid angle formula."""
    rng = random.Random(20010304)
    max_err = Decimal(0)
    for _ in range(25):
        pts = []
        for _ in range(3):
            v = (
                Decimal(str(rng.gauss(0, 1))),
                Decimal(str(rng.gauss(0, 1))),
                Decimal(str(rng.gauss(0, 1))),
            )
            pts.append(normalize(v))
        a, b, c = pts
        if abs(det3(a, b, c)) < Decimal("1e-6"):
            continue
        alpha = spherical_angle(a, b, c)
        beta = spherical_angle(b, c, a)
        gamma = spherical_angle(c, a, b)
        gb_area = alpha + beta + gamma - PI
        os_area = solid_angle_oosterom_strackee(a, b, c)
        err = abs(gb_area - os_area)
        if err > max_err:
            max_err = err
        assert err < Decimal("1e-50"), f"Gauss-Bonnet mismatch: {err}"
    print(f"[PASS] Gauss-Bonnet vs Oosterom-Strackee on 25 random spherical triangles: max_err = {max_err:.2e}")


def test_regular_dodecahedron():
    """Construct exact regular dodecahedron centred at 0, project to S^2, verify all angles and areas."""
    sqrt5 = Decimal(5).sqrt()
    phi = (Decimal(1) + sqrt5) / Decimal(2)
    inv_phi = Decimal(1) / phi  # equals phi - 1

    # 20 vertices of regular dodecahedron centred at 0, circumradius sqrt(3)
    vertices = []
    for sx in (-1, 1):
        for sy in (-1, 1):
            for sz in (-1, 1):
                vertices.append((Decimal(sx), Decimal(sy), Decimal(sz)))
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            vertices.append((Decimal(0), Decimal(s1) * inv_phi, Decimal(s2) * phi))
            vertices.append((Decimal(s1) * inv_phi, Decimal(s2) * phi, Decimal(0)))
            vertices.append((Decimal(s2) * phi, Decimal(0), Decimal(s1) * inv_phi))

    assert len(vertices) == 20
    sqrt3 = Decimal(3).sqrt()
    for v in vertices:
        assert abs(norm(v) - sqrt3) < Decimal("1e-55")

    # Identify edges by Euclidean distance = 2 / phi
    edge_len = Decimal(2) / phi
    adj = {i: [] for i in range(20)}
    edges = []
    for i in range(20):
        for j in range(i + 1, 20):
            d = norm(sub(vertices[i], vertices[j]))
            if abs(d - edge_len) < Decimal("1e-50"):
                edges.append((i, j))
                adj[i].append(j)
                adj[j].append(i)

    assert len(edges) == 30, f"Expected 30 edges, got {len(edges)}"
    assert all(len(adj[i]) == 3 for i in range(20)), "Every vertex must have degree 3"

    # 12 face normal directions (dual icosahedron vertices)
    face_normals_raw = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            face_normals_raw.append((Decimal(0), Decimal(s1) * phi, Decimal(s2)))
            face_normals_raw.append((Decimal(s1) * phi, Decimal(s2), Decimal(0)))
            face_normals_raw.append((Decimal(s2), Decimal(0), Decimal(s1) * phi))
    assert len(face_normals_raw) == 12

    phi2 = phi * phi
    faces = []
    for n_raw in face_normals_raw:
        n_unit = normalize(n_raw)
        face_idx = []
        for idx, v in enumerate(vertices):
            val = dot(v, n_raw)
            if abs(val - phi2) < Decimal("1e-50"):
                face_idx.append(idx)
            else:
                assert val < phi2 - Decimal("1e-10"), "Vertex outside half-space!"
        assert len(face_idx) == 5, f"Expected 5 vertices per face, got {len(face_idx)}"

        # Order the 5 vertices cyclically around n_unit
        center = scale(Decimal(1) / Decimal(5), (
            sum(vertices[i][0] for i in face_idx),
            sum(vertices[i][1] for i in face_idx),
            sum(vertices[i][2] for i in face_idx),
        ))
        # Build orthonormal frame (e1, e2) in the face plane
        e1 = normalize(sub(vertices[face_idx[0]], center))
        e2 = cross(n_unit, e1)

        def cyc_key(idx):
            rel = sub(vertices[idx], center)
            return dec_atan2(dot(rel, e2), dot(rel, e1))

        face_idx.sort(key=cyc_key)
        # Verify consecutive vertices are actual edges of the dodecahedron
        for k in range(5):
            assert face_idx[(k + 1) % 5] in adj[face_idx[k]]
        faces.append((n_unit, face_idx))

    # Euler characteristic check
    V, E, F = len(vertices), len(edges), len(faces)
    assert V == 20 and E == 30 and F == 12 and V - E + F == 2
    print(f"[PASS] Dodecahedron combinatorics: V={V}, E={E}, F={F}, V-E+F={V-E+F}, vertex degree=3")

    # Project vertices radially onto S^2
    proj = [normalize(v) for v in vertices]

    expected_spherical_angle = Decimal(2) * PI / Decimal(3)
    expected_spherical_side = dec_acos(sqrt5 / Decimal(3))
    expected_face_area = PI / Decimal(3)
    expected_euclid_angle = Decimal(3) * PI / Decimal(5)

    max_sph_angle_err = Decimal(0)
    max_sph_side_err = Decimal(0)
    max_area_gb_err = Decimal(0)
    max_area_os_err = Decimal(0)
    max_euclid_angle_err = Decimal(0)
    total_area_gb = Decimal(0)
    total_area_os = Decimal(0)

    for n_unit, fidx in faces:
        # Check Euclidean planar pentagon angles = 3*pi/5 (108 deg)
        for k in range(5):
            prev_v = vertices[fidx[(k - 1) % 5]]
            curr_v = vertices[fidx[k]]
            next_v = vertices[fidx[(k + 1) % 5]]
            u1 = normalize(sub(prev_v, curr_v))
            u2 = normalize(sub(next_v, curr_v))
            e_ang = dec_acos(dot(u1, u2))
            max_euclid_angle_err = max(max_euclid_angle_err, abs(e_ang - expected_euclid_angle))

        # Check spherical pentagon side lengths and internal angles
        pverts = [proj[i] for i in fidx]
        for k in range(5):
            prev_p = pverts[(k - 1) % 5]
            curr_p = pverts[k]
            next_p = pverts[(k + 1) % 5]
            side = dec_acos(dot(curr_p, next_p))
            ang = spherical_angle(curr_p, prev_p, next_p)
            max_sph_side_err = max(max_sph_side_err, abs(side - expected_spherical_side))
            max_sph_angle_err = max(max_sph_angle_err, abs(ang - expected_spherical_angle))

        # Triangulate pentagon from pverts[0] into 3 spherical triangles:
        # (0, 1, 2), (0, 2, 3), (0, 3, 4)
        tris = [(pverts[0], pverts[1], pverts[2]),
                (pverts[0], pverts[2], pverts[3]),
                (pverts[0], pverts[3], pverts[4])]
        area_gb = Decimal(0)
        area_os = Decimal(0)
        for a, b, c in tris:
            # Verify positive orientation w.r.t. face normal (strict convexity)
            assert det3(a, b, c) > 0
            alpha = spherical_angle(a, b, c)
            beta = spherical_angle(b, c, a)
            gamma = spherical_angle(c, a, b)
            area_gb += alpha + beta + gamma - PI
            area_os += solid_angle_oosterom_strackee(a, b, c)

        max_area_gb_err = max(max_area_gb_err, abs(area_gb - expected_face_area))
        max_area_os_err = max(max_area_os_err, abs(area_os - expected_face_area))
        total_area_gb += area_gb
        total_area_os += area_os

    assert max_euclid_angle_err < Decimal("1e-50")
    assert max_sph_side_err < Decimal("1e-50")
    assert max_sph_angle_err < Decimal("1e-50")
    assert max_area_gb_err < Decimal("1e-50")
    assert max_area_os_err < Decimal("1e-50")
    assert abs(total_area_gb - Decimal(4) * PI) < Decimal("1e-50")
    assert abs(total_area_os - Decimal(4) * PI) < Decimal("1e-50")

    # Also verify face-to-face dihedral angle = arccos(-1/sqrt(5)) != 2*pi/3
    # Adjacent faces share 2 vertices
    dihedral_checked = 0
    expected_dihedral = dec_acos(-Decimal(1) / sqrt5)
    for i in range(12):
        for j in range(i + 1, 12):
            shared = set(faces[i][1]).intersection(faces[j][1])
            if len(shared) == 2:
                # Internal dihedral angle between faces is pi - arccos(n1 . n2) = arccos(-n1 . n2)
                dih = dec_acos(-dot(faces[i][0], faces[j][0]))
                assert abs(dih - expected_dihedral) < Decimal("1e-50")
                dihedral_checked += 1
    assert dihedral_checked == 30

    # Verify sum of the 3 spherical pentagon angles around each of the 20 vertices equals 2*pi
    for v_idx in range(20):
        incident_angles = []
        for _, fidx in faces:
            if v_idx in fidx:
                k = fidx.index(v_idx)
                ang = spherical_angle(proj[v_idx], proj[fidx[(k - 1) % 5]], proj[fidx[(k + 1) % 5]])
                incident_angles.append(ang)
        assert len(incident_angles) == 3
        assert abs(sum(incident_angles) - Decimal(2) * PI) < Decimal("1e-50")

    print(f"[PASS] All 60 Euclidean face angles = 3*pi/5 (108 deg): max_err = {max_euclid_angle_err:.2e}")
    print(f"[PASS] All 30 Euclidean face dihedral angles = arccos(-1/sqrt(5)) (~{float(expected_dihedral)*180/math.pi:.4f} deg)")
    print(f"[PASS] All 60 spherical pentagon sides = arccos(sqrt(5)/3) (~{float(expected_spherical_side)*180/math.pi:.4f} deg): max_err = {max_sph_side_err:.2e}")
    print(f"[PASS] All 60 spherical pentagon angles = 2*pi/3 (120 deg): max_err = {max_sph_angle_err:.2e}")
    print(f"[PASS] All 12 spherical pentagon areas (Gauss-Bonnet triangulation) = pi/3: max_err = {max_area_gb_err:.2e}")
    print(f"[PASS] All 12 spherical pentagon areas (Oosterom-Strackee solid angle) = pi/3: max_err = {max_area_os_err:.2e}")
    print(f"[PASS] Total tiled area of S^2 = 4*pi: gb_err = {abs(total_area_gb - 4*PI):.2e}, os_err = {abs(total_area_os - 4*PI):.2e}")
    print(f"[PASS] At all 20 vertices, 3 spherical pentagon angles sum to 2*pi")


if __name__ == "__main__":
    test_random_spherical_triangles()
    test_regular_dodecahedron()
    print("ALL CHECKS PASSED for IB/2001/P3/q4B.")
