"""Computational verification for IB/2006/P4/q2E:
Ring R = Z[X] / (3, X^2 + X + 1).
Pure Python 3.13 (no third-party packages).
"""

import itertools


# Represent elements of F_3[X] / (X^2 + X + 1) as (a, b) in {0, 1, 2}^2,
# corresponding to a*X + b mod (3, X^2 + X + 1).
ELEMENTS = [(a, b) for a in range(3) for b in range(3)]
ZERO = (0, 0)
ONE = (0, 1)


def r_add(u, v):
    return ((u[0] + v[0]) % 3, (u[1] + v[1]) % 3)


def r_neg(u):
    return ((-u[0]) % 3, (-u[1]) % 3)


def r_mul(u, v):
    # (aX + b)(cX + d) = ac X^2 + (ad + bc) X + bd
    # Since X^2 = -X - 1 in F_3[X]/(X^2+X+1):
    # = (ad + bc - ac) X + (bd - ac)
    a, b = u
    c, d = v
    return ((a * d + b * c - a * c) % 3, (b * d - a * c) % 3)


def poly_trim(p):
    """Trim trailing zeros from integer polynomial (list of coeffs low->high)."""
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_add(p, q):
    n = max(len(p), len(q))
    res = [0] * n
    for i in range(len(p)):
        res[i] += p[i]
    for i in range(len(q)):
        res[i] += q[i]
    return poly_trim(res)


def poly_sub(p, q):
    return poly_add(p, [-c for c in q])


def poly_mul(p, q):
    if not p or not q:
        return []
    res = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return poly_trim(res)


def poly_divmod_monic(f, m):
    """Exact division in Z[X] by a monic polynomial m (leading coeff 1)."""
    assert m and m[-1] == 1
    rem = poly_trim(f)
    deg_m = len(m) - 1
    if len(rem) - 1 < deg_m:
        return [], rem
    q = [0] * (len(rem) - deg_m)
    while len(rem) - 1 >= deg_m:
        shift = len(rem) - 1 - deg_m
        lead = rem[-1]
        q[shift] = lead
        for i, coeff in enumerate(m):
            rem[shift + i] -= lead * coeff
        rem = poly_trim(rem)
    return poly_trim(q), rem


def phi_Z_to_R(f):
    """Homomorphism Z[X] -> F_3[X]/(X^2+X+1) = R."""
    # Evaluate f at X = (1, 0) in R
    acc = ZERO
    x_pow = ONE
    X_elem = (1, 0)
    for coeff in f:
        c_mod = (0, coeff % 3)
        acc = r_add(acc, r_mul(c_mod, x_pow))
        x_pow = r_mul(x_pow, X_elem)
    return acc


def main():
    # 1. Cardinality and ring axioms
    assert len(ELEMENTS) == 9
    assert ONE != ZERO

    for x in ELEMENTS:
        assert r_add(x, ZERO) == x
        assert r_add(x, r_neg(x)) == ZERO
        assert r_mul(x, ONE) == x
        assert r_mul(ONE, x) == x
        for y in ELEMENTS:
            assert r_add(x, y) == r_add(y, x)
            assert r_mul(x, y) == r_mul(y, x)
            for z in ELEMENTS:
                assert r_add(r_add(x, y), z) == r_add(x, r_add(y, z))
                assert r_mul(r_mul(x, y), z) == r_mul(x, r_mul(y, z))
                assert r_mul(x, r_add(y, z)) == r_add(r_mul(x, y), r_mul(x, z))
    print(f"[PASS] R has {len(ELEMENTS)} elements and satisfies all commutative ring axioms.")

    # 2. Verify Z[X] -> R homomorphism and kernel == (3, X^2+X+1)
    M = [1, 1, 1]  # 1 + X + X^2
    assert phi_Z_to_R([3]) == ZERO
    assert phi_Z_to_R(M) == ZERO

    # Check all degree <= 3 polynomials with coefficients in {-2, -1, 0, 1, 2}
    polys = [poly_trim(list(coeffs)) for coeffs in itertools.product(range(-2, 3), repeat=4)]
    images = set()
    kernel_count = 0
    for f in polys:
        img = phi_Z_to_R(f)
        images.add(img)
        q, rem = poly_divmod_monic(f, M)
        assert poly_add(poly_mul(q, M), rem) == f
        assert len(rem) <= 2
        # Check kernel membership iff remainder has all coeffs divisible by 3
        rem_div3 = all(c % 3 == 0 for c in rem)
        if img == ZERO:
            assert rem_div3
            p = [c // 3 for c in rem]
            # Explicit decomposition f = 3*p + (X^2+X+1)*q in Z[X]
            reconstructed = poly_add(poly_mul([3], p), poly_mul(M, q))
            assert reconstructed == f
            kernel_count += 1
        else:
            assert not rem_div3
    assert len(images) == 9
    # Check homomorphism on pairs of degree <= 2 polynomials with coeffs in {-1, 0, 1}
    small_polys = [poly_trim(list(c)) for c in itertools.product(range(-1, 2), repeat=3)]
    for f in small_polys:
        for g in small_polys:
            assert phi_Z_to_R(poly_add(f, g)) == r_add(phi_Z_to_R(f), phi_Z_to_R(g))
            assert phi_Z_to_R(poly_mul(f, g)) == r_mul(phi_Z_to_R(f), phi_Z_to_R(g))
    print(
        f"[PASS] Surjective homomorphism Z[X] -> R verified on {len(polys)} polynomials "
        f"({kernel_count} in kernel, each explicitly decomposed in (3, X^2+X+1))."
    )

    # 3. Check integral domain property: find zero-divisors, nilpotents, units
    zero_divisors = []
    nilpotents = []
    units = []
    for x in ELEMENTS:
        if x == ZERO:
            continue
        if any(y != ZERO and r_mul(x, y) == ZERO for y in ELEMENTS):
            zero_divisors.append(x)
        if r_mul(x, x) == ZERO:
            nilpotents.append(x)
        if any(r_mul(x, y) == ONE for y in ELEMENTS):
            units.append(x)

    # Specific witness u = X - 1 = X + 2 = (1, 2)
    u = phi_Z_to_R([-1, 1])
    assert u == (1, 2)
    assert u != ZERO
    assert r_mul(u, u) == ZERO

    # Exact identity in Z[X]: (X - 1)^2 = (X^2 + X + 1) - 3X
    lhs = poly_mul([-1, 1], [-1, 1])
    rhs = poly_sub(M, [0, 3])
    assert lhs == rhs

    # Factorisation in F_3[X]: X^2 + X + 1 == (X - 1)^2 mod 3
    for x_val in range(3):
        assert (x_val**2 + x_val + 1) % 3 == ((x_val - 1) ** 2) % 3

    print(f"[PASS] Nonzero zero-divisors: {zero_divisors} (u = X - 1 = {u}, u^2 = {r_mul(u, u)}).")
    print(f"[PASS] Nonzero nilpotents (x^2 = 0): {nilpotents}; units ({len(units)}): {units}.")
    print("[PASS] Exact Z[X] identity verified: (X - 1)^2 = (X^2 + X + 1) - 3X.")

    # 4. Verify isomorphism R ~= F_3[Y]/(Y^2) via aX + b = a(Y + 1) + b = (a+b) + aY
    def dual_add(p, q):
        return ((p[0] + q[0]) % 3, (p[1] + q[1]) % 3)

    def dual_mul(p, q):
        # (c0 + c1 Y)(d0 + d1 Y) = c0 d0 + (c0 d1 + c1 d0) Y
        return ((p[0] * q[0]) % 3, (p[0] * q[1] + p[1] * q[0]) % 3)

    def iso(x):
        a, b = x
        return ((a + b) % 3, a % 3)

    iso_images = {iso(x) for x in ELEMENTS}
    assert len(iso_images) == 9
    assert iso(ONE) == (1, 0)
    for x in ELEMENTS:
        for y in ELEMENTS:
            assert iso(r_add(x, y)) == dual_add(iso(x), iso(y))
            assert iso(r_mul(x, y)) == dual_mul(iso(x), iso(y))
    print("[PASS] Explicit ring isomorphism R ~= F_3[Y]/(Y^2) verified on all 81 pairs.")
    print("ALL CHECKS PASSED: |R| = 9, and R is NOT an integral domain.")


if __name__ == "__main__":
    main()
