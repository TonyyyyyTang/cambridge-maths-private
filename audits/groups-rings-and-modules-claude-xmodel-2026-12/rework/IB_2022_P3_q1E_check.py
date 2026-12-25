#!/usr/bin/env python3
"""Computational verification for IB/2022/P3/q1E (blind rework)."""

from fractions import Fraction
from itertools import product


def check_second_isomorphism_theorem_commutative():
    """Verify R+J is a unital subring and R/(R cap J) ~= (R+J)/J on S = (Z/12Z) x (Z/12Z)."""
    S = [(a, b) for a in range(12) for b in range(12)]
    zero = (0, 0)
    one = (1, 1)

    def add(x, y):
        return ((x[0] + y[0]) % 12, (x[1] + y[1]) % 12)

    def sub(x, y):
        return ((x[0] - y[0]) % 12, (x[1] - y[1]) % 12)

    def mul(x, y):
        return ((x[0] * y[0]) % 12, (x[1] * y[1]) % 12)

    R = {(a, a) for a in range(12)}
    J = {(a, b) for a in range(12) if a % 2 == 0 for b in range(12) if b % 6 == 0}

    # Verify R is a unital subring and J is an ideal of S
    assert zero in R and one in R
    assert all(sub(x, y) in R and mul(x, y) in R for x in R for y in R)
    assert zero in J
    assert all(sub(x, y) in J for x in J for y in J)
    assert all(mul(s, j) in J and mul(j, s) in J for s in S for j in J)

    # Check R + J is a proper unital subring of S
    RJ = {add(r, j) for r in R for j in J}
    assert zero in RJ and one in RJ
    assert len(RJ) < len(S)
    assert all(sub(x, y) in RJ and mul(x, y) in RJ for x in RJ for y in RJ)
    assert J.issubset(RJ)

    # Check R cap J is a nontrivial ideal of R
    R_cap_J = R & J
    assert len(R_cap_J) == 2
    assert zero in R_cap_J
    assert all(sub(x, y) in R_cap_J for x in R_cap_J for y in R_cap_J)
    assert all(mul(r, x) in R_cap_J and mul(x, r) in R_cap_J for r in R for x in R_cap_J)

    # Build quotients R/(R cap J) and (R+J)/J
    def coset(x, ideal):
        return frozenset(add(x, i) for i in ideal)

    Q1 = {coset(r, R_cap_J) for r in R}
    Q2 = {coset(x, J) for x in RJ}
    assert len(Q1) == len(R) // len(R_cap_J)
    assert len(Q2) == len(RJ) // len(J)
    assert len(Q1) == len(Q2)

    # Check canonical isomorphism phi_bar(r + (R cap J)) = r + J
    phi_bar = {}
    for r in R:
        c1 = coset(r, R_cap_J)
        c2 = coset(r, J)
        if c1 in phi_bar:
            assert phi_bar[c1] == c2, "Map not well-defined"
        phi_bar[c1] = c2

    assert set(phi_bar.keys()) == Q1
    assert set(phi_bar.values()) == Q2
    assert len(set(phi_bar.values())) == len(Q1)  # bijective

    # Check ring homomorphism properties on all pairs
    assert phi_bar[coset(one, R_cap_J)] == coset(one, J)
    for r1 in R:
        for r2 in R:
            assert phi_bar[coset(add(r1, r2), R_cap_J)] == coset(add(r1, r2), J)
            assert phi_bar[coset(mul(r1, r2), R_cap_J)] == coset(mul(r1, r2), J)

    print(
        f"[OK] Commutative 2nd Iso Thm on (Z/12Z)^2: "
        f"|S|={len(S)}, |R|={len(R)}, |J|={len(J)}, |R+J|={len(RJ)}, |R cap J|={len(R_cap_J)}, "
        f"|R/(R cap J)|={len(Q1)} == |(R+J)/J|={len(Q2)}"
    )


def check_second_isomorphism_theorem_noncommutative():
    """Verify R+J and 2nd Iso Thm on non-commutative S = M_2(Z/4Z)."""
    def mat_add(A, B):
        return tuple((a + b) % 4 for a, b in zip(A, B))

    def mat_sub(A, B):
        return tuple((a - b) % 4 for a, b in zip(A, B))

    def mat_mul(A, B):
        a, b, c, d = A
        e, f, g, h = B
        return (
            (a * e + b * g) % 4,
            (a * f + b * h) % 4,
            (c * e + d * g) % 4,
            (c * f + d * h) % 4,
        )

    S = list(product(range(4), repeat=4))
    zero = (0, 0, 0, 0)
    one = (1, 0, 0, 1)

    # R = upper triangular matrices over Z/4Z; J = 2 * M_2(Z/4Z)
    R = {(a, b, 0, d) for a in range(4) for b in range(4) for d in range(4)}
    J = {(a, b, c, d) for a in (0, 2) for b in (0, 2) for c in (0, 2) for d in (0, 2)}

    assert zero in R and one in R
    assert all(mat_sub(x, y) in R and mat_mul(x, y) in R for x in R for y in R)
    assert all(mat_mul(s, j) in J and mat_mul(j, s) in J for s in S for j in J)

    RJ = {mat_add(r, j) for r in R for j in J}
    assert zero in RJ and one in RJ
    assert all(mat_sub(x, y) in RJ and mat_mul(x, y) in RJ for x in RJ for y in RJ)

    R_cap_J = R & J
    def coset(x, ideal):
        return frozenset(mat_add(x, i) for i in ideal)

    Q1 = {coset(r, R_cap_J) for r in R}
    Q2 = {coset(x, J) for x in RJ}
    assert len(Q1) == len(Q2) == 8

    phi_bar = {}
    for r in R:
        c1, c2 = coset(r, R_cap_J), coset(r, J)
        if c1 in phi_bar:
            assert phi_bar[c1] == c2
        phi_bar[c1] = c2
    assert set(phi_bar.values()) == Q2
    assert phi_bar[coset(one, R_cap_J)] == coset(one, J)
    for r1 in R:
        for r2 in R:
            assert phi_bar[coset(mat_add(r1, r2), R_cap_J)] == coset(mat_add(r1, r2), J)
            assert phi_bar[coset(mat_mul(r1, r2), R_cap_J)] == coset(mat_mul(r1, r2), J)

    print(
        f"[OK] Non-commutative 2nd Iso Thm on M_2(Z/4Z): "
        f"|R|={len(R)}, |J|={len(J)}, |R+J|={len(RJ)}, |R cap J|={len(R_cap_J)}, "
        f"|R/(R cap J)|={len(Q1)} == |(R+J)/J|={len(Q2)}"
    )


def poly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def poly_add(p, q):
    n = max(len(p), len(q))
    res = [Fraction(0)] * n
    for i, c in enumerate(p):
        res[i] += c
    for i, c in enumerate(q):
        res[i] += c
    return poly_trim(res)


def poly_mul(p, q):
    if not p or not q:
        return ()
    res = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return poly_trim(res)


def poly_eval(p, x):
    val = Fraction(0)
    for c in reversed(p):
        val = val * x + c
    return val


def poly_divmod_monic_linear(p, a):
    """Divide p(X) by (X - a) in Q[X], returning (q, r) with p = (X-a)*q + r."""
    p = list(p)
    if not p:
        return (), Fraction(0)
    deg = len(p) - 1
    q = [Fraction(0)] * deg
    rem = p[-1]
    for i in range(deg - 1, -1, -1):
        q[i] = rem
        rem = p[i] + a * rem
    return poly_trim(q), rem


def check_ring_1():
    """Verify Q[X]/(X+2) ~= Q has characteristic 0 and is a field."""
    # Test ev_{-2} and division by (X + 2) = (X - (-2)) on a grid of polynomials
    coeffs = [Fraction(-2), Fraction(-1), Fraction(0), Fraction(1), Fraction(2), Fraction(1, 2)]
    polys = [poly_trim(c) for c in product(coeffs[:4], repeat=4)]

    x_plus_2 = (Fraction(2), Fraction(1))
    for f in polys:
        q, r = poly_divmod_monic_linear(f, Fraction(-2))
        reconstructed = poly_add(poly_mul(x_plus_2, q), (r,) if r != 0 else ())
        assert reconstructed == f
        assert r == poly_eval(f, Fraction(-2))

    # Homomorphism check on sample pairs
    sample = polys[:40]
    for f in sample:
        for g in sample:
            assert poly_eval(poly_add(f, g), Fraction(-2)) == poly_eval(f, Fraction(-2)) + poly_eval(g, Fraction(-2))
            assert poly_eval(poly_mul(f, g), Fraction(-2)) == poly_eval(f, Fraction(-2)) * poly_eval(g, Fraction(-2))

    # Characteristic 0 check: n * 1 != 0 mod (X+2) for n = 1..100
    for n in range(1, 101):
        _, r = poly_divmod_monic_linear((Fraction(n),), Fraction(-2))
        assert r == Fraction(n) != 0

    # Field check: every nonzero coset representative r in Q has inverse 1/r mod (X+2)
    for num in range(-5, 6):
        if num == 0:
            continue
        c = Fraction(num, 3)
        inv = Fraction(1) / c
        _, r = poly_divmod_monic_linear(poly_mul((c,), (inv,)), Fraction(-2))
        assert r == Fraction(1)

    print("[OK] Q[X]/(X+2): division algorithm matches ev_{-2}, isomorphic to Q, char = 0, is a field.")


def check_ring_2():
    """Verify Z[X]/(3, X^2+X+1) ~= F_3[X]/(X^2+X+1) ~= F_3[Y]/(Y^2), char = 3, NOT a field."""
    # Elements of F_3[X]/(X^2 + X + 1) represented as (a, b) for a + b*X with a, b in {0, 1, 2}.
    # Since X^2 = -X - 1 = 2X + 2 in F_3[X]/(X^2 + X + 1):
    # (a + bX)(c + dX) = ac + (ad + bc)X + bd(2 + 2X) = (ac + 2bd) + (ad + bc + 2bd)X (mod 3).
    elems = [(a, b) for a in range(3) for b in range(3)]
    zero = (0, 0)
    one = (1, 0)

    def r_add(u, v):
        return ((u[0] + v[0]) % 3, (u[1] + v[1]) % 3)

    def r_mul(u, v):
        a, b = u
        c, d = v
        return ((a * c + 2 * b * d) % 3, (a * d + b * c + 2 * b * d) % 3)

    # Verify ring axioms
    for x in elems:
        assert r_add(x, zero) == x
        assert r_mul(x, one) == x
        for y in elems:
            assert r_add(x, y) == r_add(y, x)
            assert r_mul(x, y) == r_mul(y, x)
            for z in elems:
                assert r_add(r_add(x, y), z) == r_add(x, r_add(y, z))
                assert r_mul(r_mul(x, y), z) == r_mul(x, r_mul(y, z))
                assert r_mul(x, r_add(y, z)) == r_add(r_mul(x, y), r_mul(x, z))

    # Characteristic
    acc = zero
    char = None
    for n in range(1, 10):
        acc = r_add(acc, one)
        if acc == zero:
            char = n
            break
    assert char == 3, f"Expected char 3, got {char}"

    # Verify (X - 1)^2 = X^2 + X + 1 = 0 in F_3[X]/(X^2+X+1)
    # Note X - 1 = 2 + X = (2, 1)
    alpha = (2, 1)
    assert alpha != zero
    assert r_mul(alpha, alpha) == zero

    # Classify units, zero divisors, nilpotents
    units = []
    zero_divisors = []
    nilpotents = []
    for x in elems:
        has_inv = any(r_mul(x, y) == one for y in elems)
        if has_inv:
            units.append(x)
        if x != zero and any(y != zero and r_mul(x, y) == zero for y in elems):
            zero_divisors.append(x)
        # Check nilpotency
        p = x
        for _ in range(1, 10):
            if p == zero:
                nilpotents.append(x)
                break
            p = r_mul(p, x)

    assert len(elems) == 9
    assert len(units) == 6
    assert zero_divisors == [(1, 2), (2, 1)]  # 2(X-1) and (X-1)
    assert nilpotents == [(0, 0), (1, 2), (2, 1)]

    # Verify kernel of psi: Z[X] -> F_3[X]/(X^2+X+1) equals (3, X^2+X+1) on degree <= 3 integer polys
    def psi_Z(coeffs):
        # Evaluate polynomial with integer coeffs at X = (0, 1) in F_3[X]/(X^2+X+1)
        res = zero
        x_pow = one
        X = (0, 1)
        for c in coeffs:
            term = ((c * x_pow[0]) % 3, (c * x_pow[1]) % 3)
            res = r_add(res, term)
            x_pow = r_mul(x_pow, X)
        return res

    checked_kernel = 0
    for c0, c1, c2, c3 in product(range(-2, 3), repeat=4):
        f = [c0, c1, c2, c3]
        # Polynomial division of f by monic X^2 + X + 1 in Z[X]:
        # c3 X^3 + c2 X^2 + c1 X + c0 = (X^2+X+1)(c3 X + (c2 - c3)) + (c1 - c2) X + (c0 - c2 + c3)
        q1 = c3
        q0 = c2 - c3
        r1 = c1 - c2
        r0 = c0 - c2 + c3
        # Check identity in Z[X]
        assert q0 + r0 == c0
        assert q1 + q0 + r1 == c1
        assert q1 + q0 == c2
        assert q1 == c3
        # f in (3, X^2+X+1) iff r0 and r1 are divisible by 3
        in_ideal = (r0 % 3 == 0) and (r1 % 3 == 0)
        in_kernel = psi_Z(f) == zero
        assert in_ideal == in_kernel
        checked_kernel += 1

    # Verify explicit ring isomorphism with F_3[Y]/(Y^2) via X |-> Y + 1 (i.e. Y = X - 1)
    def d_add(u, v):
        return ((u[0] + v[0]) % 3, (u[1] + v[1]) % 3)

    def d_mul(u, v):
        return ((u[0] * v[0]) % 3, (u[0] * v[1] + u[1] * v[0]) % 3)

    # a + bX = a + b(Y + 1) = (a + b) + bY
    iso = {u: ((u[0] + u[1]) % 3, u[1]) for u in elems}
    assert len(set(iso.values())) == 9
    assert iso[one] == (1, 0)
    for u in elems:
        for v in elems:
            assert iso[r_add(u, v)] == d_add(iso[u], iso[v])
            assert iso[r_mul(u, v)] == d_mul(iso[u], iso[v])

    print(
        f"[OK] Z[X]/(3, X^2+X+1) ~= F_3[X]/(X^2+X+1) ~= F_3[Y]/(Y^2): "
        f"|ring|={len(elems)}, char={char}, units={len(units)}, "
        f"nonzero zero-divisors={zero_divisors} (alpha=X-1=(2,1) has alpha^2=0), "
        f"kernel verified on {checked_kernel} Z[X] polynomials; NOT a field."
    )


if __name__ == "__main__":
    check_second_isomorphism_theorem_commutative()
    check_second_isomorphism_theorem_noncommutative()
    check_ring_1()
    check_ring_2()
    print("ALL CHECKS PASSED.")
