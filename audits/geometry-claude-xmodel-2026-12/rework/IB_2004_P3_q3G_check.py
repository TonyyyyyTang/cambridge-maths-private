"""Independent pure-Python verification for IB/2004/P3/q3G."""

from fractions import Fraction
import itertools
import math


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a):
    return math.sqrt(dot(a, a))


def check_combinatorial_euler():
    """Verify via exact rational arithmetic that p=5, q>=3 yields uniquely q=3 and (V,E,F)=(20,30,12)."""
    p = 5
    solutions = []
    for q in range(3, 1001):
        # E * (2/q + 2/p - 1) = 2
        coeff = Fraction(2, q) + Fraction(2, p) - 1
        if coeff > 0:
            E = Fraction(2, 1) / coeff
            F = Fraction(2, p) * E
            V = Fraction(2, q) * E
            assert E.denominator == 1 and F.denominator == 1 and V.denominator == 1
            E_i, F_i, V_i = int(E), int(F), int(V)
            assert V_i - E_i + F_i == 2
            assert p * F_i == 2 * E_i
            assert q * V_i == 2 * E_i
            solutions.append((q, V_i, E_i, F_i))
        else:
            # Verify q >= 4 always gives coeff < 0
            assert q >= 4 and coeff < 0

    assert solutions == [(3, 20, 30, 12)], f"Unexpected solutions: {solutions}"

    # Also verify all 5 Platonic solids (p >= 3, q >= 3)
    platonic = []
    for pp in range(3, 20):
        for qq in range(3, 20):
            coeff = Fraction(2, qq) + Fraction(2, pp) - 1
            if coeff > 0:
                E = int(Fraction(2, 1) / coeff)
                F = int(Fraction(2, pp) * E)
                V = int(Fraction(2, qq) * E)
                platonic.append((pp, qq, V, E, F))
    assert len(platonic) == 5
    assert [x for x in platonic if x[0] == 5] == [(5, 3, 20, 30, 12)]
    return solutions[0], platonic


def check_dodecahedron_geometry():
    """Build an explicit regular dodecahedron in R^3 and verify V=20, E=30, F=12, regularity, convexity."""
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    inv_phi = 1.0 / phi

    verts = []
    # 8 vertices (+-1, +-1, +-1)
    for s1, s2, s3 in itertools.product((-1.0, 1.0), repeat=3):
        verts.append((s1, s2, s3))
    # 12 vertices: cyclic permutations of (0, +-phi, +-1/phi)
    for s1, s2 in itertools.product((-1.0, 1.0), repeat=2):
        verts.append((0.0, s1 * phi, s2 * inv_phi))
        verts.append((s2 * inv_phi, 0.0, s1 * phi))
        verts.append((s1 * phi, s2 * inv_phi, 0.0))

    V = len(verts)
    assert V == 20

    # All vertices distinct and lie on sphere of radius sqrt(3)
    for i in range(V):
        assert abs(norm(verts[i]) - math.sqrt(3.0)) < 1e-12
        for j in range(i + 1, V):
            assert norm(sub(verts[i], verts[j])) > 1.0

    # Find minimum edge length (= 2/phi) and edges
    dists = [norm(sub(verts[i], verts[j])) for i in range(V) for j in range(i + 1, V)]
    edge_len = min(dists)
    assert abs(edge_len - 2.0 / phi) < 1e-12

    edges = []
    adj = {i: set() for i in range(V)}
    for i in range(V):
        for j in range(i + 1, V):
            if abs(norm(sub(verts[i], verts[j])) - edge_len) < 1e-9:
                edges.append((i, j))
                adj[i].add(j)
                adj[j].add(i)

    E = len(edges)
    assert E == 30
    assert all(len(adj[i]) == 3 for i in range(V))

    # Find faces as coplanar 5-cycles whose plane bounds all remaining vertices strictly on one side
    faces = set()
    for v0 in range(V):
        for v1 in adj[v0]:
            for v2 in adj[v1]:
                if v2 == v0:
                    continue
                # Plane determined by (v0, v1, v2)
                n_vec = cross(sub(verts[v1], verts[v0]), sub(verts[v2], verts[v0]))
                n_len = norm(n_vec)
                assert n_len > 1e-9
                n_unit = tuple(c / n_len for c in n_vec)
                d0 = dot(n_unit, verts[v0])
                # Orient outward (away from origin, so d0 > 0)
                if d0 < 0:
                    n_unit = tuple(-c for c in n_unit)
                    d0 = -d0
                on_plane = []
                strictly_inside = 0
                for k in range(V):
                    val = dot(n_unit, verts[k]) - d0
                    if abs(val) < 1e-9:
                        on_plane.append(k)
                    elif val < -1e-9:
                        strictly_inside += 1
                if len(on_plane) == 5 and strictly_inside == 15:
                    faces.add(frozenset(on_plane))

    F = len(faces)
    assert F == 12

    # Verify each face is a regular pentagon (5-cycle with all interior angles = 3*pi/5)
    edge_face_count = {e: 0 for e in edges}
    vert_face_count = {i: 0 for i in range(V)}
    for face in faces:
        fverts = list(face)
        # Reconstruct cyclic order along edges within face
        cycle = [fverts[0]]
        while len(cycle) < 5:
            cur = cycle[-1]
            nbrs = [w for w in adj[cur] if w in face and (len(cycle) == 1 or w != cycle[-2])]
            cycle.append(nbrs[0])
        assert cycle[0] in adj[cycle[-1]]
        assert len(set(cycle)) == 5

        for idx in range(5):
            prev_v = cycle[(idx - 1) % 5]
            curr_v = cycle[idx]
            next_v = cycle[(idx + 1) % 5]
            u1 = sub(verts[prev_v], verts[curr_v])
            u2 = sub(verts[next_v], verts[curr_v])
            cos_ang = dot(u1, u2) / (norm(u1) * norm(u2))
            ang = math.acos(max(-1.0, min(1.0, cos_ang)))
            assert abs(ang - 3.0 * math.pi / 5.0) < 1e-12
            e_pair = (min(curr_v, next_v), max(curr_v, next_v))
            edge_face_count[e_pair] += 1
            vert_face_count[curr_v] += 1

    assert all(c == 2 for c in edge_face_count.values())
    assert all(c == 3 for c in vert_face_count.values())
    assert V - E + F == 2
    assert 5 * F == 2 * E == 60
    assert 3 * V == 2 * E == 60

    return V, E, F, edge_len


def main():
    sol, platonic = check_combinatorial_euler()
    V, E, F, edge_len = check_dodecahedron_geometry()
    print("IB/2004/P3/q3G verification summary:")
    print(f"  Unique combinatorial solution for p=5, q>=3: q={sol[0]}, (V, E, F)=({sol[1]}, {sol[2]}, {sol[3]})")
    print(f"  All 5 Platonic (p, q, V, E, F): {platonic}")
    print(f"  Explicit regular dodecahedron check: V={V}, E={E}, F={F}, edge_len={edge_len:.10f}, V-E+F={V-E+F}")
    print("  Convexity, coplanarity, 108-deg interior angles, 2 faces/edge, 3 faces/vertex verified.")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
