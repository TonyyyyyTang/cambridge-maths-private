#!/usr/bin/env python3
"""
Exact pure-Python computational verification for IB/2008/P1/q10G:
  (i)   A_4 is not simple (explicit normal Klein four-subgroup V_4).
  (ii)  Rot(D) for a regular dodecahedron D (exact coordinates in Q(sqrt(5)))
        is a simple group of order 60, with conjugacy class sizes {1, 12, 12, 15, 20}.
  (iii) Rot(D) is isomorphic to A_5 via its conjugation action on the 5
        centralizers C_G(s) of elements of order 2.
"""

from fractions import Fraction
from itertools import permutations
import math


# ---------------------------------------------------------------------------
# Exact arithmetic in Q(sqrt(5))
# ---------------------------------------------------------------------------
class QSqrt5:
    """Exact element a + b*sqrt(5) with a, b in Q."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)

    def __eq__(self, other):
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return self.a == other.a and self.b == other.b

    def __hash__(self):
        return hash((self.a, self.b))

    def __neg__(self):
        return QSqrt5(-self.a, -self.b)

    def __add__(self, other):
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return QSqrt5(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return QSqrt5(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return QSqrt5(
            self.a * other.a + 5 * self.b * other.b,
            self.a * other.b + self.b * other.a,
        )

    def inv(self):
        denom = self.a * self.a - 5 * self.b * self.b
        if denom == 0:
            raise ZeroDivisionError("Division by zero in Q(sqrt(5))")
        return QSqrt5(self.a / denom, -self.b / denom)

    def __truediv__(self, other):
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return self * other.inv()

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def to_float(self):
        return float(self.a) + float(self.b) * math.sqrt(5.0)

    def __repr__(self):
        if self.b == 0:
            return f"{self.a}"
        if self.a == 0:
            return f"({self.b})*sqrt(5)"
        sign = "+" if self.b > 0 else "-"
        return f"({self.a} {sign} {abs(self.b)}*sqrt(5))"


ZERO = QSqrt5(0)
ONE = QSqrt5(1)
PHI = QSqrt5(Fraction(1, 2), Fraction(1, 2))        # (1 + sqrt(5)) / 2
INV_PHI = QSqrt5(Fraction(-1, 2), Fraction(1, 2))   # (sqrt(5) - 1) / 2 = phi - 1
assert PHI * INV_PHI == ONE


# ---------------------------------------------------------------------------
# Exact 3x3 linear algebra over Q(sqrt(5))
# ---------------------------------------------------------------------------
def vec_sub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def vec_add(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def vec_neg(u):
    return (-u[0], -u[1], -u[2])


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def dist_sq(u, v):
    d = vec_sub(u, v)
    return dot(d, d)


def mat_mul(A, B):
    return tuple(
        tuple(
            A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j]
            for j in range(3)
        )
        for i in range(3)
    )


def mat_vec(A, v):
    return tuple(A[i][0] * v[0] + A[i][1] * v[1] + A[i][2] * v[2] for i in range(3))


def mat_T(A):
    return tuple(tuple(A[j][i] for j in range(3)) for i in range(3))


def mat_det(A):
    return (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )


def mat_trace(A):
    return A[0][0] + A[1][1] + A[2][2]


def mat_inv_3x3(A):
    d = mat_det(A)
    if d.is_zero():
        raise ValueError("Singular 3x3 matrix")
    inv_d = d.inv()
    cof = [
        [
            (A[(i + 1) % 3][(j + 1) % 3] * A[(i + 2) % 3][(j + 2) % 3]
             - A[(i + 1) % 3][(j + 2) % 3] * A[(i + 2) % 3][(j + 1) % 3])
            for j in range(3)
        ]
        for i in range(3)
    ]
    # Transpose of cofactor matrix divided by det
    return tuple(tuple(cof[j][i] * inv_d for j in range(3)) for i in range(3))


IDENTITY_3 = (
    (ONE, ZERO, ZERO),
    (ZERO, ONE, ZERO),
    (ZERO, ZERO, ONE),
)


# ---------------------------------------------------------------------------
# Permutation utilities (1-indexed tuple representation of S_n)
# ---------------------------------------------------------------------------
def perm_compose(p, q):
    """Return p o q, where (p o q)(i) = p(q(i))."""
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p):
    inv = [0] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    return tuple(inv)


def perm_sign(p):
    inv_count = 0
    n = len(p)
    for i in range(n):
        for j in range(i + 1, n):
            if p[i] > p[j]:
                inv_count += 1
    return 1 if inv_count % 2 == 0 else -1


# ---------------------------------------------------------------------------
# Part (i): Verify A_4 is not simple
# ---------------------------------------------------------------------------
def check_part_i():
    print("=== Part (i): A_4 is not simple ===")
    S4 = list(permutations(range(4)))
    A4 = [p for p in S4 if perm_sign(p) == 1]
    assert len(A4) == 12

    V4 = {
        (0, 1, 2, 3),  # e
        (1, 0, 3, 2),  # (12)(34)
        (2, 3, 0, 1),  # (13)(24)
        (3, 2, 1, 0),  # (14)(23)
    }
    assert len(V4) == 4
    assert V4.issubset(set(A4))
    # Subgroup check
    for x in V4:
        assert perm_inv(x) in V4
        for y in V4:
            assert perm_compose(x, y) in V4
            assert perm_compose(x, y) == perm_compose(y, x)  # abelian
    # Normality check
    for g in A4:
        g_inv = perm_inv(g)
        for v in V4:
            assert perm_compose(perm_compose(g, v), g_inv) in V4

    # Check conjugacy classes of A_4 to confirm V_4 is the unique proper non-trivial normal subgroup
    classes = []
    remaining = set(A4)
    while remaining:
        x = next(iter(remaining))
        cl = {perm_compose(perm_compose(g, x), perm_inv(g)) for g in A4}
        classes.append(cl)
        remaining -= cl
    class_sizes = sorted(len(c) for c in classes)
    assert class_sizes == [1, 3, 4, 4]
    print(f"|A_4| = {len(A4)}, |V_4| = {len(V4)}, V_4 normal in A_4: True")
    print(f"A_4 conjugacy class sizes: {class_sizes}")


# ---------------------------------------------------------------------------
# Part (ii) & (iii): Exact regular dodecahedron D and Rot(D)
# ---------------------------------------------------------------------------
def check_parts_ii_and_iii():
    print("\n=== Part (ii): Regular dodecahedron D and Rot(D) ===")
    # 20 vertices of a regular dodecahedron centered at the origin
    vertices = []
    for s1 in (-ONE, ONE):
        for s2 in (-ONE, ONE):
            for s3 in (-ONE, ONE):
                vertices.append((s1, s2, s3))
    for s1 in (-ONE, ONE):
        for s2 in (-ONE, ONE):
            vertices.append((ZERO, s1 * INV_PHI, s2 * PHI))
            vertices.append((s1 * INV_PHI, s2 * PHI, ZERO))
            vertices.append((s2 * PHI, ZERO, s1 * INV_PHI))

    assert len(vertices) == 20
    assert len(set(vertices)) == 20
    V_set = set(vertices)

    # Verify all vertices lie on sphere of radius sqrt(3) and -V = V
    three = QSqrt5(3)
    for v in vertices:
        assert dot(v, v) == three
        assert vec_neg(v) in V_set

    # Compute exact edge length squared = 4 * phi^(-2) = 6 - 2*sqrt(5)
    edge_len_sq = QSqrt5(6, -2)
    adj = {v: [] for v in vertices}
    edges = []
    for i in range(len(vertices)):
        for j in range(i + 1, len(vertices)):
            d2 = dist_sq(vertices[i], vertices[j])
            assert d2.to_float() >= edge_len_sq.to_float() - 1e-12
            if d2 == edge_len_sq:
                adj[vertices[i]].append(vertices[j])
                adj[vertices[j]].append(vertices[i])
                edges.append((vertices[i], vertices[j]))

    assert len(edges) == 30
    assert all(len(adj[v]) == 3 for v in vertices)
    print(f"Vertices V = {len(vertices)}, Edges E = {len(edges)}, all vertex degrees = 3")

    # Find the 12 regular pentagonal faces (coplanar 5-cycles)
    faces = set()
    for v0 in vertices:
        nbrs = adj[v0]
        for a in range(3):
            for b in range(a + 1, 3):
                v1, v4 = nbrs[a], nbrs[b]
                nvec = cross(vec_sub(v1, v0), vec_sub(v4, v0))
                # Find unique common plane 5-cycle v0-v1-v2-v3-v4-v0
                for v2 in adj[v1]:
                    if v2 == v0 or not dot(nvec, vec_sub(v2, v0)).is_zero():
                        continue
                    for v3 in adj[v2]:
                        if v3 == v1 or v3 not in adj[v4]:
                            continue
                        if dot(nvec, vec_sub(v3, v0)).is_zero():
                            faces.add(frozenset([v0, v1, v2, v3, v4]))
    assert len(faces) == 12
    assert len(vertices) - len(edges) + len(faces) == 2
    print(f"Faces F = {len(faces)}, Euler check V - E + F = {len(vertices) - len(edges) + len(faces)}")

    # Exhaustively find ALL rotational symmetries in SO(3) preserving V_set:
    # Fix v0 and its 3 neighbors (n0, n1, n2). Notice (v0, n0, n1) is a basis of R^3
    # (check det != 0). Any g in Rot(D) maps v0 to some v in V and maps {n0, n1, n2}
    # bijectively to adj[v] (6 permutations per v -> 120 candidates in O(3), 60 in SO(3)).
    v0 = vertices[0]
    n0, n1, n2 = adj[v0]
    # Columns of B0 are v0, n0, n1
    B0 = tuple(tuple([v0[r], n0[r], n1[r]][c] for c in range(3)) for r in range(3))
    assert not mat_det(B0).is_zero()
    B0_inv = mat_inv_3x3(B0)

    rot_D = []
    full_sym_count = 0
    for v in vertices:
        for m0, m1, m2 in permutations(adj[v]):
            B = tuple(tuple([v[r], m0[r], m1[r]][c] for c in range(3)) for r in range(3))
            M = mat_mul(B, B0_inv)
            # Check orthogonal (M^T M == I) and preserves all 20 vertices
            if mat_mul(mat_T(M), M) != IDENTITY_3:
                continue
            if all(mat_vec(M, u) in V_set for u in vertices):
                full_sym_count += 1
                if mat_det(M) == ONE:
                    rot_D.append(M)

    assert full_sym_count == 120
    assert len(rot_D) == 60
    assert len(set(rot_D)) == 60
    rot_set = set(rot_D)

    # Verify group closure and inverses
    for g in rot_D:
        assert mat_T(g) in rot_set
    for g in rot_D:
        for h in rot_D:
            assert mat_mul(g, h) in rot_set
    print(f"|Full Sym(D)| = {full_sym_count}, |Rot(D)| = {len(rot_D)} (closed subgroup of SO(3))")

    # Compute exact element orders
    def elem_order(M):
        cur = IDENTITY_3
        for k in range(1, 61):
            cur = mat_mul(cur, M)
            if cur == IDENTITY_3:
                return k
        raise AssertionError("Order > 60")

    order_counts = {}
    for g in rot_D:
        o = elem_order(g)
        order_counts[o] = order_counts.get(o, 0) + 1
    assert order_counts == {1: 1, 2: 15, 3: 20, 5: 24}
    print(f"Element order counts: {dict(sorted(order_counts.items()))}")

    # Compute exact conjugacy classes of Rot(D)
    conj_classes = []
    remaining = set(rot_D)
    while remaining:
        x = next(iter(remaining))
        cl = {mat_mul(mat_mul(g, x), mat_T(g)) for g in rot_D}
        conj_classes.append(cl)
        remaining -= cl

    class_summary = sorted(
        (
            (len(cl), elem_order(next(iter(cl))), mat_trace(next(iter(cl))))
            for cl in conj_classes
        ),
        key=lambda t: (t[0], t[1], t[2].to_float()),
    )
    class_sizes = [s for s, _, _ in class_summary]
    assert class_sizes == [1, 12, 12, 15, 20]
    print("Conjugacy classes (size, element order, exact trace):")
    for size, ord_, tr in class_summary:
        print(f"  size={size:2d}, order={ord_}, trace={tr}")

    # Verify trace separation of the two order-5 conjugacy classes
    order5_traces = [tr for _, ord_, tr in class_summary if ord_ == 5]
    assert set(order5_traces) == {PHI, ONE - PHI}

    # Verify simplicity: check all sums of 1 + subset of {12, 12, 15, 20}
    non_id_sizes = [12, 12, 15, 20]
    possible_normal_orders = set()
    for mask in range(1 << len(non_id_sizes)):
        total = 1 + sum(non_id_sizes[i] for i in range(len(non_id_sizes)) if (mask >> i) & 1)
        if 60 % total == 0:
            possible_normal_orders.add(total)
    assert possible_normal_orders == {1, 60}
    print(f"Possible orders of normal subgroups (dividing 60): {sorted(possible_normal_orders)} => Rot(D) is simple!")

    # -----------------------------------------------------------------------
    # Part (iii): Isomorphism Rot(D) -> A_5 via centralizers of order-2 elements
    # -----------------------------------------------------------------------
    print("\n=== Part (iii): Rot(D) ~= A_5 via the 5 Klein four-subgroups ===")
    C2 = [g for g in rot_D if elem_order(g) == 2]
    assert len(C2) == 15

    # Compute centralizer C_G(s) for each s in C2
    centralizers = {}
    for s in C2:
        cent = frozenset(g for g in rot_D if mat_mul(g, s) == mat_mul(s, g))
        assert len(cent) == 4
        # Verify abelian and every non-identity element has order 2
        for x in cent:
            if x != IDENTITY_3:
                assert elem_order(x) == 2
            for y in cent:
                assert mat_mul(x, y) == mat_mul(y, x)
        centralizers[s] = cent

    P_list = sorted(set(centralizers.values()), key=lambda fs: sorted(str(m) for m in fs))
    assert len(P_list) == 5

    # Verify the 5 sets (P \ {I}) partition C2 into 5 disjoint triples
    union_non_id = set()
    for P in P_list:
        non_id = P - {IDENTITY_3}
        assert len(non_id) == 3
        assert union_non_id.isdisjoint(non_id)
        union_non_id |= non_id
    assert union_non_id == set(C2)

    # Geometric bonus check: for each P, the 3 axes of its 3 half-turns are mutually orthogonal!
    for idx, P in enumerate(P_list):
        axes = []
        for s in P - {IDENTITY_3}:
            # Axis of a half-turn s is the +1 eigenspace: any non-zero column of s + I
            found_axis = None
            for col in range(3):
                cand = tuple(s[r][col] + IDENTITY_3[r][col] for r in range(3))
                if any(not c.is_zero() for c in cand):
                    found_axis = cand
                    break
            assert found_axis is not None
            assert mat_vec(s, found_axis) == found_axis
            axes.append(found_axis)
        assert len(axes) == 3
        for a in range(3):
            for b in range(a + 1, 3):
                assert dot(axes[a], axes[b]).is_zero()
    print("Number of distinct centralizers C_G(s) (s in C_2): 5 (partitioning C_2 into 5 orthogonal triples)")

    # Build conjugation homomorphism phi: Rot(D) -> S_5
    P_index = {P: i for i, P in enumerate(P_list)}
    phi = {}
    for g in rot_D:
        g_inv = mat_T(g)
        perm = tuple(
            P_index[frozenset(mat_mul(mat_mul(g, x), g_inv) for x in P)]
            for P in P_list
        )
        phi[g] = perm

    # Verify homomorphism property on ALL 60 * 60 = 3600 pairs
    for g in rot_D:
        for h in rot_D:
            assert phi[mat_mul(g, h)] == perm_compose(phi[g], phi[h])

    # Verify injectivity and image == A_5
    image = set(phi.values())
    A5 = {p for p in permutations(range(5)) if perm_sign(p) == 1}
    assert len(image) == 60
    assert image == A5
    print(f"Homomorphism phi: Rot(D) -> S_5 checked on all 3600 pairs: injective, |im(phi)| = {len(image)}, im(phi) == A_5: True")


if __name__ == "__main__":
    check_part_i()
    check_parts_ii_and_iii()
    print("\nALL CHECKS PASSED.")
