#!/usr/bin/env python3
"""Computational verification for IB/2023/P3/q1E (blind rework)."""

from itertools import product


class PrimeField:
    """Finite field F_p for prime p."""
    def __init__(self, p):
        self.p = p
        self.q = p
        self.elems = list(range(p))
        self.zero = 0
        self.one = 1

    def add(self, a, b):
        return (a + b) % self.p

    def sub(self, a, b):
        return (a - b) % self.p

    def mul(self, a, b):
        return (a * b) % self.p

    def inv(self, a):
        assert a != 0
        return pow(a, self.p - 2, self.p)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def label(self, a):
        return str(a)


class F4Field:
    """Finite field F_4 = F_2[w]/(w^2 + w + 1) = {0, 1, w, w+1}.
    Represented as pairs (c0, c1) for c0 + c1*w with c0, c1 in {0, 1}.
    """
    def __init__(self):
        self.q = 4
        self.zero = (0, 0)
        self.one = (1, 0)
        self.w = (0, 1)
        self.w1 = (1, 1)
        self.elems = [self.zero, self.one, self.w, self.w1]
        self._labels = {
            (0, 0): "0",
            (1, 0): "1",
            (0, 1): "w",
            (1, 1): "w+1",
        }
        self._verify_field_axioms()

    def add(self, x, y):
        return ((x[0] + y[0]) % 2, (x[1] + y[1]) % 2)

    def sub(self, x, y):
        return self.add(x, y)

    def mul(self, x, y):
        # (a + bw)(c + dw) = ac + (ad + bc)w + bd(w + 1) = (ac + bd) + (ad + bc + bd)w
        a, b = x
        c, d = y
        return ((a * c + b * d) % 2, (a * d + b * c + b * d) % 2)

    def inv(self, x):
        assert x != self.zero
        for y in self.elems:
            if self.mul(x, y) == self.one:
                return y
        raise ValueError(f"No inverse for {x}")

    def div(self, x, y):
        return self.mul(x, self.inv(y))

    def label(self, x):
        return self._labels[x]

    def _verify_field_axioms(self):
        # Verify w^2 + w + 1 = 0
        w2 = self.mul(self.w, self.w)
        assert w2 == self.w1
        assert self.add(self.add(w2, self.w), self.one) == self.zero
        for x in self.elems:
            assert self.add(x, self.zero) == x
            assert self.mul(x, self.one) == x
            if x != self.zero:
                assert self.mul(x, self.inv(x)) == self.one
            for y in self.elems:
                assert self.add(x, y) == self.add(y, x)
                assert self.mul(x, y) == self.mul(y, x)
                for z in self.elems:
                    assert self.add(self.add(x, y), z) == self.add(x, self.add(y, z))
                    assert self.mul(self.mul(x, y), z) == self.mul(x, self.mul(y, z))
                    assert self.mul(x, self.add(y, z)) == self.add(self.mul(x, y), self.mul(x, z))


INF = "INF"


def mat_det(F, A):
    a, b, c, d = A
    return F.sub(F.mul(a, d), F.mul(b, c))


def mat_mul(F, A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (
        F.add(F.mul(a, e), F.mul(b, g)),
        F.add(F.mul(a, f), F.mul(b, h)),
        F.add(F.mul(c, e), F.mul(d, g)),
        F.add(F.mul(c, f), F.mul(d, h)),
    )


def mobius_act(F, A, z):
    a, b, c, d = A
    if z == INF:
        if c == F.zero:
            return INF
        return F.div(a, c)
    denom = F.add(F.mul(c, z), d)
    if denom == F.zero:
        return INF
    num = F.add(F.mul(a, z), b)
    return F.div(num, denom)


def perm_sign(perm_indices):
    """Compute sign (+1 or -1) of a permutation given as a list/tuple of 0..n-1."""
    n = len(perm_indices)
    assert sorted(perm_indices) == list(range(n))
    inversions = 0
    for i in range(n):
        for j in range(i + 1, n):
            if perm_indices[i] > perm_indices[j]:
                inversions += 1
    return 1 if inversions % 2 == 0 else -1


def disjoint_cycles(perm_indices, labels):
    """Return disjoint cycle notation string for a permutation."""
    n = len(perm_indices)
    visited = [False] * n
    cycles = []
    for i in range(n):
        if not visited[i]:
            cyc = []
            cur = i
            while not visited[cur]:
                visited[cur] = True
                cyc.append(labels[cur])
                cur = perm_indices[cur]
            if len(cyc) > 1:
                cycles.append("(" + " ".join(cyc) + ")")
    return "".join(cycles) if cycles else "id"


def check_general_field(F, name, check_all_pairs=True):
    q = F.q
    X = list(F.elems) + [INF]
    idx = {x: i for i, x in enumerate(X)}
    I2 = (F.one, F.zero, F.zero, F.one)

    GL2 = [A for A in product(F.elems, repeat=4) if mat_det(F, A) != F.zero]
    Z = {(lam, F.zero, F.zero, lam) for lam in F.elems if lam != F.zero}

    assert len(GL2) == (q * q - 1) * (q * q - q)
    assert len(Z) == q - 1
    assert Z.issubset(set(GL2))

    # Build permutation representation Phi: GL2(F) -> Sym(X)
    Phi = {}
    for A in GL2:
        perm = tuple(idx[mobius_act(F, A, x)] for x in X)
        assert len(set(perm)) == q + 1  # bijection
        Phi[A] = perm

    # Action axiom 1: I2 acts trivially
    id_perm = tuple(range(q + 1))
    assert Phi[I2] == id_perm

    # Action axiom 2: (AB).x = A.(B.x)
    if check_all_pairs:
        for A in GL2:
            pA = Phi[A]
            for B in GL2:
                pB = Phi[B]
                comp = tuple(pA[pB[i]] for i in range(q + 1))
                assert Phi[mat_mul(F, A, B)] == comp
    else:
        # Check on a large deterministic subset (first 60 x all)
        for A in GL2[:60]:
            pA = Phi[A]
            for B in GL2:
                pB = Phi[B]
                comp = tuple(pA[pB[i]] for i in range(q + 1))
                assert Phi[mat_mul(F, A, B)] == comp

    # Verify kernel of Phi is EXACTLY Z
    ker_Phi = {A for A in GL2 if Phi[A] == id_perm}
    assert ker_Phi == Z

    # Build quotient G = GL2/Z via cosets and check phi: G -> S_{q+1} is well-defined & injective
    cosets = {}
    for A in GL2:
        coset = frozenset(mat_mul(F, A, z) for z in Z)
        if coset in cosets:
            assert cosets[coset] == Phi[A], "phi not well-defined on cosets"
        cosets[coset] = Phi[A]

    expected_G_order = q * (q - 1) * (q + 1)
    assert len(cosets) == expected_G_order
    assert len(set(cosets.values())) == expected_G_order  # injective!

    print(
        f"[OK] {name} (q={q}): |GL2|={len(GL2)}, |Z|={len(Z)}, |G|={len(cosets)}, "
        f"ker(Phi)==Z verified, phi: G -> S_{q+1} injective "
        f"({'all pairs' if check_all_pairs else '60xall pairs'} verified)."
    )
    return GL2, Z, Phi, cosets, X, idx


def check_F4_sylow_and_A5():
    F = F4Field()
    GL2, Z, Phi, cosets, X, idx = check_general_field(F, "F_4", check_all_pairs=True)
    labels = [F.label(x) if x != INF else "inf" for x in X]

    assert len(GL2) == 180
    assert len(Z) == 3
    assert len(cosets) == 60

    # Construct U = {[[1, b], [0, 1]] : b in F_4}
    U = [(F.one, b, F.zero, F.one) for b in F.elems]
    assert all(u in GL2 for u in U)
    assert len(U) == 4
    # Verify U is a subgroup isomorphic to C2 x C2
    for u1 in U:
        assert mat_mul(F, u1, u1) == (F.one, F.zero, F.zero, F.one)
        for u2 in U:
            assert mat_mul(F, u1, u2) in U
            assert mat_mul(F, u1, u2) == mat_mul(F, u2, u1)

    # Verify U cap Z = {I_2}
    assert set(U) & Z == {(F.one, F.zero, F.zero, F.one)}

    # Construct P = UZ/Z <= G
    P = [frozenset(mat_mul(F, u, z) for z in Z) for u in U]
    assert len(set(P)) == 4

    # Verify P is a subgroup of G of order 4 = 2^2 (Sylow 2-subgroup since |G|=60=4*15)
    assert 60 % 4 == 0 and (60 // 4) % 2 == 1
    P_set = set(P)
    for c1 in P:
        for c2 in P:
            a1 = next(iter(c1))
            a2 = next(iter(c2))
            prod_coset = frozenset(mat_mul(F, mat_mul(F, a1, a2), z) for z in Z)
            assert prod_coset in P_set

    # Inspect phi(P) explicitly
    print("Explicit permutations for P = UZ/Z on {0, 1, w, w+1, inf}:")
    phi_P = []
    for b, u, coset in zip(F.elems, U, P):
        perm = cosets[coset]
        sgn = perm_sign(perm)
        cyc = disjoint_cycles(perm, labels)
        print(f"  b = {F.label(b):3s}: u_b = [[1, {F.label(b)}], [0, 1]] -> {cyc:20s} (sign = {sgn:+d})")
        assert sgn == 1, f"Odd permutation found for b={b}"
        phi_P.append(perm)

    # Check expected exact cycle decompositions
    expected_cycles = {
        F.zero: "id",
        F.one: "(0 1)(w w+1)",
        F.w: "(0 w)(1 w+1)",
        F.w1: "(0 w+1)(1 w)",
    }
    for b, coset in zip(F.elems, P):
        assert disjoint_cycles(cosets[coset], labels) == expected_cycles[b]

    # Bonus check: verify ALL 60 elements of phi(G) are even, so phi(G) = A_5,
    # and all 5 Sylow 2-subgroups (conjugates of P) lie in A_5.
    all_signs = {perm_sign(perm) for perm in cosets.values()}
    assert all_signs == {1}, "Expected phi(G) <= A_5"

    # Count distinct conjugates of P in G (should be n_2 = 5)
    G_cosets = list(cosets.keys())
    conjugates = set()
    for g_coset in G_cosets:
        g = next(iter(g_coset))
        # compute g^{-1}
        a, b, c, d = g
        det = mat_det(F, g)
        inv_det = F.inv(det)
        g_inv = (F.mul(d, inv_det), F.mul(b, inv_det), F.mul(c, inv_det), F.mul(a, inv_det))
        assert mat_mul(F, g, g_inv) == (F.one, F.zero, F.zero, F.one)
        conj_P = frozenset(
            frozenset(mat_mul(F, mat_mul(F, mat_mul(F, g, next(iter(p_c))), g_inv), z) for z in Z)
            for p_c in P
        )
        conjugates.add(conj_P)
    assert len(conjugates) == 5

    print(
        f"[OK] F_4 Sylow 2-subgroup P verified: |P|=4, P ~= C2 x C2, phi(P) <= A_5, "
        f"phi(G) == A_5 (|A_5|=60), and all {len(conjugates)} Sylow 2-subgroups of G map into A_5."
    )


if __name__ == "__main__":
    check_general_field(PrimeField(2), "F_2", check_all_pairs=True)
    check_general_field(PrimeField(3), "F_3", check_all_pairs=True)
    check_F4_sylow_and_A5()
    check_general_field(PrimeField(5), "F_5", check_all_pairs=False)
    print("ALL CHECKS PASSED.")
