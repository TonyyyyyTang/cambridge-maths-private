#!/usr/bin/env python3
"""
Computational verification for IB/2009/P3/q1F:
1. F[X] is a principal ideal domain for a field F
   (checked over F_2, F_3, F_4, F_5, and Q; plus contrast with Z[X]).
2. The ideal I = (X, Y) in F[X, Y] is not principal
   (checked over F_2, F_3, F_4, F_5, and Q).

Pure Python 3.13 (zero third-party dependencies).
"""

from fractions import Fraction
import itertools


# ---------------------------------------------------------------------------
# Field arithmetic helpers: F_p (prime p), F_4 = F_2[t]/(t^2+t+1), or Q
# ---------------------------------------------------------------------------

class Field:
    def __init__(self, kind):
        """
        kind:
          - int p (prime): finite field F_p
          - 'F4': finite field F_4 = F_2[t]/(t^2 + t + 1) with elements 0,1,2,3
                  representing 0, 1, a, a+1 (a^2 = a + 1)
          - 'Q': rational field via Fraction
        """
        self.kind = kind
        if kind == "Q":
            self.name = "Q"
        elif kind == "F4":
            self.name = "F_4"
            self._f4_mul = (
                (0, 0, 0, 0),
                (0, 1, 2, 3),
                (0, 2, 3, 1),
                (0, 3, 1, 2),
            )
            self._f4_inv = {1: 1, 2: 3, 3: 2}
        else:
            assert isinstance(kind, int) and kind >= 2
            self.p = kind
            self.name = f"F_{kind}"

    @property
    def zero(self):
        return Fraction(0) if self.kind == "Q" else 0

    @property
    def one(self):
        return Fraction(1) if self.kind == "Q" else 1

    def norm(self, a):
        if self.kind == "Q":
            return Fraction(a)
        if self.kind == "F4":
            assert a in (0, 1, 2, 3)
            return a
        return a % self.p

    def add(self, a, b):
        if self.kind == "Q":
            return a + b
        if self.kind == "F4":
            return a ^ b
        return (a + b) % self.p

    def sub(self, a, b):
        if self.kind == "Q":
            return a - b
        if self.kind == "F4":
            return a ^ b
        return (a - b) % self.p

    def mul(self, a, b):
        if self.kind == "Q":
            return a * b
        if self.kind == "F4":
            return self._f4_mul[a][b]
        return (a * b) % self.p

    def neg(self, a):
        if self.kind == "Q":
            return -a
        if self.kind == "F4":
            return a
        return (-a) % self.p

    def inv(self, a):
        a = self.norm(a)
        if a == self.zero:
            raise ZeroDivisionError("Cannot invert 0 in a field")
        if self.kind == "Q":
            return Fraction(1, 1) / a
        if self.kind == "F4":
            return self._f4_inv[a]
        return pow(a, -1, self.p)

    def elements(self):
        if self.kind == "F4":
            return [0, 1, 2, 3]
        assert isinstance(self.kind, int), "Only finite fields can be enumerated"
        return list(range(self.p))


def verify_finite_field_axioms(F):
    els = F.elements()
    assert F.one != F.zero
    for a in els:
        assert F.add(a, F.zero) == a
        assert F.mul(a, F.one) == a
        assert F.add(a, F.neg(a)) == F.zero
        if a != F.zero:
            assert F.mul(a, F.inv(a)) == F.one
        for b in els:
            assert F.add(a, b) == F.add(b, a)
            assert F.mul(a, b) == F.mul(b, a)
            for c in els:
                assert F.add(F.add(a, b), c) == F.add(a, F.add(b, c))
                assert F.mul(F.mul(a, b), c) == F.mul(a, F.mul(b, c))
                assert F.mul(a, F.add(b, c)) == F.add(F.mul(a, b), F.mul(a, c))


# ---------------------------------------------------------------------------
# Univariate polynomials F[X]: tuples (c_0, ..., c_d) with c_d != 0; () = 0
# ---------------------------------------------------------------------------

def poly_trim(coeffs, F):
    c = [F.norm(x) for x in coeffs]
    while c and c[-1] == F.zero:
        c.pop()
    return tuple(c)


def poly_deg(f):
    return None if len(f) == 0 else len(f) - 1


def poly_add(f, g, F):
    n = max(len(f), len(g))
    res = [
        F.add(f[i] if i < len(f) else F.zero, g[i] if i < len(g) else F.zero)
        for i in range(n)
    ]
    return poly_trim(res, F)


def poly_sub(f, g, F):
    n = max(len(f), len(g))
    res = [
        F.sub(f[i] if i < len(f) else F.zero, g[i] if i < len(g) else F.zero)
        for i in range(n)
    ]
    return poly_trim(res, F)


def poly_mul(f, g, F):
    if not f or not g:
        return ()
    res = [F.zero] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            res[i + j] = F.add(res[i + j], F.mul(a, b))
    return poly_trim(res, F)


def poly_divmod(f, g, F):
    """Division algorithm in F[X] for g != 0. Returns (q, r) with f = q*g + r."""
    assert g, "Division by zero polynomial"
    r = list(f)
    lc_g_inv = F.inv(g[-1])
    if len(r) < len(g):
        return (), tuple(r)
    q = [F.zero] * (len(r) - len(g) + 1)
    while len(r) >= len(g):
        shift = len(r) - len(g)
        coeff = F.mul(r[-1], lc_g_inv)
        q[shift] = coeff
        for j in range(len(g)):
            r[shift + j] = F.sub(r[shift + j], F.mul(coeff, g[j]))
        while r and r[-1] == F.zero:
            r.pop()
    return poly_trim(q, F), tuple(r)


def poly_egcd(f, g, F):
    """Extended Euclidean algorithm: returns (d, u, v) with d monic (or 0) and u*f + v*g = d."""
    r0, r1 = f, g
    u0, u1 = (F.one,), ()
    v0, v1 = (), (F.one,)
    while r1:
        q, r2 = poly_divmod(r0, r1, F)
        u2 = poly_sub(u0, poly_mul(q, u1, F), F)
        v2 = poly_sub(v0, poly_mul(q, v1, F), F)
        r0, r1 = r1, r2
        u0, u1 = u1, u2
        v0, v1 = v1, v2
    if r0:
        inv_lc = F.inv(r0[-1])
        scale = (inv_lc,)
        r0 = poly_mul(r0, scale, F)
        u0 = poly_mul(u0, scale, F)
        v0 = poly_mul(v0, scale, F)
    return r0, u0, v0


def all_univariate_polys(F, max_deg):
    """All polynomials in F[X] of degree <= max_deg (including 0)."""
    els = F.elements()
    polys = [poly_trim(coeffs, F) for coeffs in itertools.product(els, repeat=max_deg + 1)]
    return sorted(set(polys), key=lambda p: (len(p), p))


# ---------------------------------------------------------------------------
# Bivariate polynomials F[X, Y]: dict {(i, j): coeff} with coeff != 0
# ---------------------------------------------------------------------------

def bi_trim(d, F):
    return {k: F.norm(v) for k, v in d.items() if F.norm(v) != F.zero}


def bi_add(f, g, F):
    res = dict(f)
    for k, v in g.items():
        res[k] = F.add(res.get(k, F.zero), v)
    return bi_trim(res, F)


def bi_mul(f, g, F):
    res = {}
    for (i1, j1), a in f.items():
        for (i2, j2), b in g.items():
            k = (i1 + i2, j1 + j2)
            res[k] = F.add(res.get(k, F.zero), F.mul(a, b))
    return bi_trim(res, F)


def bi_deg_x(f):
    return None if not f else max(i for i, _ in f.keys())


def bi_deg_y(f):
    return None if not f else max(j for _, j in f.keys())


def bi_const_term(f, F):
    return f.get((0, 0), F.zero)


def bi_y_coeff(f, j, F):
    """Return coefficient of Y^j as a univariate polynomial in F[X]."""
    terms = {i: c for (i, jj), c in f.items() if jj == j}
    if not terms:
        return ()
    max_i = max(terms.keys())
    return poly_trim([terms.get(i, F.zero) for i in range(max_i + 1)], F)


def all_bivariate_polys(F, max_dx, max_dy):
    """All polynomials in F[X, Y] with deg_X <= max_dx and deg_Y <= max_dy."""
    monomials = [(i, j) for i in range(max_dx + 1) for j in range(max_dy + 1)]
    els = F.elements()
    return [
        {m: v for m, v in zip(monomials, vals) if v != F.zero}
        for vals in itertools.product(els, repeat=len(monomials))
    ]


# ---------------------------------------------------------------------------
# Verification tests
# ---------------------------------------------------------------------------

def test_part1_finite_field(kind, max_deg_div, max_deg_ideal, max_deg_uniq):
    F = Field(kind)
    verify_finite_field_axioms(F)

    polys = all_univariate_polys(F, max_deg_div)
    non_zero = [f for f in polys if f]

    # 1a. Integral domain & degree additivity
    mul_checked = 0
    for f in polys:
        for g in polys:
            prod = poly_mul(f, g, F)
            mul_checked += 1
            if not f or not g:
                assert prod == ()
            else:
                assert prod != (), f"Zero divisor found in {F.name}[X]: {f} * {g} = 0"
                assert poly_deg(prod) == poly_deg(f) + poly_deg(g)

    # 1b. Division algorithm existence
    div_checked = 0
    for f in polys:
        for g in non_zero:
            q, r = poly_divmod(f, g, F)
            div_checked += 1
            assert poly_add(poly_mul(q, g, F), r, F) == f
            assert r == () or poly_deg(r) < poly_deg(g)

    # 1c. Division algorithm global uniqueness (r = f - q*g is determined by q,
    #     and deg(r) < deg(g) forces deg(q) <= deg(f), so searching all q of deg <= max_deg_uniq
    #     is exhaustive over the entire ring F[X]).
    u_polys = all_univariate_polys(F, max_deg_uniq)
    u_nz = [f for f in u_polys if f]
    uniq_checked = 0
    for f in u_polys:
        for g in u_nz:
            dg = poly_deg(g)
            matches = 0
            for q in u_polys:
                r = poly_sub(f, poly_mul(q, g, F), F)
                if r == () or poly_deg(r) < dg:
                    matches += 1
            assert matches == 1, f"Non-unique divmod for {f}, {g} in {F.name}[X]"
            uniq_checked += 1

    # 1d. Every 2-generator ideal (f1, f2) is principal = (d), where d is a monic
    #     minimal-degree non-zero element; plus 3-generator ideal checks.
    ideal_polys = all_univariate_polys(F, max_deg_ideal)
    ideal_pairs = 0
    for f1 in ideal_polys:
        for f2 in ideal_polys:
            d, u, v = poly_egcd(f1, f2, F)
            ideal_pairs += 1
            assert poly_add(poly_mul(u, f1, F), poly_mul(v, f2, F), F) == d
            if d == ():
                assert f1 == () and f2 == ()
            else:
                assert d[-1] == F.one  # monic
                assert poly_divmod(f1, d, F)[1] == ()
                assert poly_divmod(f2, d, F)[1] == ()

    # Spot-check 3-generator ideals (f1, f2, f3) = (d)
    triples_polys = all_univariate_polys(F, 1)
    triples_checked = 0
    for f1 in triples_polys:
        for f2 in triples_polys:
            d12, u1, u2 = poly_egcd(f1, f2, F)
            for f3 in triples_polys:
                d, a, u3 = poly_egcd(d12, f3, F)
                c1 = poly_mul(a, u1, F)
                c2 = poly_mul(a, u2, F)
                comb = poly_add(
                    poly_add(poly_mul(c1, f1, F), poly_mul(c2, f2, F), F),
                    poly_mul(u3, f3, F),
                    F,
                )
                assert comb == d
                if d:
                    assert poly_divmod(f1, d, F)[1] == ()
                    assert poly_divmod(f2, d, F)[1] == ()
                    assert poly_divmod(f3, d, F)[1] == ()
                triples_checked += 1

    print(
        f"[Part 1 | {F.name}[X]] "
        f"domain/deg: {mul_checked}, "
        f"divmod: {div_checked}, "
        f"uniqueness: {uniq_checked}, "
        f"2-gen PID: {ideal_pairs}, "
        f"3-gen PID: {triples_checked} -- ALL PASSED"
    )


def test_part1_rationals():
    F = Field("Q")
    samples = [
        (),
        (Fraction(3, 2),),
        (Fraction(-1, 3), Fraction(2, 5)),
        (Fraction(1), Fraction(0), Fraction(-1)),
        (Fraction(1, 2), Fraction(-3, 4), Fraction(1, 6), Fraction(5, 7)),
        (Fraction(-2), Fraction(3), Fraction(-1), Fraction(0), Fraction(1)),
    ]
    checks = 0
    for f in samples:
        for g in samples:
            prod = poly_mul(f, g, F)
            if f and g:
                assert prod != ()
                assert poly_deg(prod) == poly_deg(f) + poly_deg(g)
            if g:
                q, r = poly_divmod(f, g, F)
                assert poly_add(poly_mul(q, g, F), r, F) == f
                assert r == () or poly_deg(r) < poly_deg(g)
            d, u, v = poly_egcd(f, g, F)
            assert poly_add(poly_mul(u, f, F), poly_mul(v, g, F), F) == d
            if d:
                assert d[-1] == Fraction(1)
                assert poly_divmod(f, d, F)[1] == ()
                assert poly_divmod(g, d, F)[1] == ()
            checks += 1
    print(f"[Part 1 | Q[X]] sample pairs (domain, divmod, PID/Bezout): {checks} -- ALL PASSED")


def test_non_field_contrast_Z_X():
    """Confirm why 'F is a field' is needed: in Z[X], I = (2, X) is not principal."""
    # Any element 2*p(X) + X*q(X) has even constant term, so 1 not in (2, X).
    # Any common divisor g in Z[X] of 2 and X has deg(g) = 0 (since deg(2) = 0)
    # and divides 2 and 1 (leading coeff of X), hence g in {1, -1}, which would give 1 in (g).
    common_divisors = []
    for g0 in range(-5, 6):
        if g0 == 0:
            continue
        if 2 % g0 == 0 and 1 % g0 == 0:
            common_divisors.append(g0)
    assert set(common_divisors) == {-1, 1}
    for p0 in range(-5, 6):
        for q0 in range(-5, 6):
            const_term = 2 * p0 + 0 * q0
            assert const_term % 2 == 0 and const_term != 1
    print("[Contrast | Z[X]] (2, X) common divisors are {+-1} only, 1 not in (2, X) -- PASSED")


def test_part2_bivariate(kind, max_dx, max_dy):
    F = Field(kind)
    X = {(1, 0): F.one}
    Y = {(0, 1): F.one}
    ONE = {(0, 0): F.one}
    els = F.elements()

    # 2a. Partial-degree additivity & integral domain property on F[X, Y]
    #     Use deg <= (1, 1) for small fields (|F| <= 4) and total deg <= 1 for |F| = 5.
    if len(els) <= 4:
        bi_domain_set = all_bivariate_polys(F, 1, 1)
    else:
        bi_domain_set = [
            f for f in all_bivariate_polys(F, 1, 1) if (1, 1) not in f
        ]  # 5^3 = 125 polynomials
    deg_checks = 0
    for a in bi_domain_set:
        for b in bi_domain_set:
            prod = bi_mul(a, b, F)
            deg_checks += 1
            if not a or not b:
                assert prod == {}
            else:
                assert prod != {}
                assert bi_deg_x(prod) == bi_deg_x(a) + bi_deg_x(b)
                assert bi_deg_y(prod) == bi_deg_y(a) + bi_deg_y(b)

    # 2b. Every element p*X + q*Y of I = (X, Y) has zero constant term, so 1 not in I
    ideal_checks = 0
    for p_poly in bi_domain_set:
        for q_poly in bi_domain_set:
            elem = bi_add(bi_mul(p_poly, X, F), bi_mul(q_poly, Y, F), F)
            assert bi_const_term(elem, F) == F.zero
            assert elem != ONE
            ideal_checks += 1

    # 2c. Globally exhaustive search for ALL divisors of X and ALL divisors of Y in F[X, Y]:
    #     By partial-degree additivity:
    #       u * g = X  ==>  deg_X(u), deg_X(g) <= 1 and deg_Y(u) = deg_Y(g) = 0,
    #       v * g = Y  ==>  deg_X(v) = deg_X(g) = 0 and deg_Y(v), deg_Y(g) <= 1.
    #     We check on the larger box deg_X <= max_dx, deg_Y <= max_dy for extra confidence.
    #     (For |F| >= 4, restrict cofactor search using the proven degree bounds on X and Y.)
    if len(els) <= 3:
        box = [f for f in all_bivariate_polys(F, max_dx, max_dy) if f]
        x_candidates = box
        y_candidates = box
    else:
        x_candidates = [f for f in all_bivariate_polys(F, 1, 0) if f]
        y_candidates = [f for f in all_bivariate_polys(F, 0, 1) if f]

    divisors_of_X = set()
    for g in x_candidates:
        for u in x_candidates:
            if bi_mul(u, g, F) == X:
                assert bi_deg_y(g) == 0  # Proof step: X = u*g => deg_Y(g) = 0
                divisors_of_X.add(tuple(sorted(g.items())))

    divisors_of_Y = set()
    for g in y_candidates:
        for v in y_candidates:
            if bi_mul(v, g, F) == Y:
                divisors_of_Y.add(tuple(sorted(g.items())))
                if bi_deg_y(g) == 0:
                    # Proof step: deg_Y(g)=0 and Y = v*g => deg_Y(v)=1 and v_1(X)*g(X) = 1
                    assert bi_deg_y(v) == 1
                    v1 = bi_y_coeff(v, 1, F)
                    g0 = bi_y_coeff(g, 0, F)
                    assert poly_mul(v1, g0, F) == (F.one,)

    common_divisors = divisors_of_X & divisors_of_Y
    expected_units = {(((0, 0), c),) for c in els if c != F.zero}
    assert common_divisors == expected_units, (
        f"Unexpected common divisors of X and Y in {F.name}[X,Y]: {common_divisors}"
    )

    # 2d. Every common divisor generates the unit ideal (1) != I
    for g_key in common_divisors:
        g = dict(g_key)
        c_inv = {(0, 0): F.inv(g[(0, 0)])}
        assert bi_mul(c_inv, g, F) == ONE

    # 2e. Independent cotangent-space check in R = F[X, Y] / (X, Y)^2:
    #     |Ibar| = |F|^2, whereas every principal ideal (g_bar) <= Ibar has size <= |F|.
    q = len(els)
    Ibar = {(b, c) for b in els for c in els}
    assert len(Ibar) == q * q
    for b in els:
        for c in els:
            principal_gen = {(F.mul(a0, b), F.mul(a0, c)) for a0 in els}
            assert len(principal_gen) <= q < len(Ibar)
            assert principal_gen != Ibar

    print(
        f"[Part 2 | {F.name}[X,Y]] "
        f"partial-deg: {deg_checks}, "
        f"const-term in (X,Y): {ideal_checks}, "
        f"common divisors of X,Y: {len(common_divisors)} units only, "
        f"mod (X,Y)^2 obstruction verified -- ALL PASSED"
    )


def test_part2_rationals():
    F = Field("Q")
    X = {(1, 0): F.one}
    Y = {(0, 1): F.one}
    samples = [
        {(0, 0): Fraction(2, 3)},
        X,
        Y,
        {(0, 0): Fraction(1), (1, 0): Fraction(-2), (0, 1): Fraction(5, 2)},
        {(2, 0): Fraction(1), (1, 1): Fraction(-1, 3), (0, 2): Fraction(7)},
    ]
    checks = 0
    for a in samples:
        for b in samples:
            prod = bi_mul(a, b, F)
            assert prod != {}
            assert bi_deg_x(prod) == bi_deg_x(a) + bi_deg_x(b)
            assert bi_deg_y(prod) == bi_deg_y(a) + bi_deg_y(b)
            elem = bi_add(bi_mul(a, X, F), bi_mul(b, Y, F), F)
            assert bi_const_term(elem, F) == F.zero
            checks += 1
    print(f"[Part 2 | Q[X,Y]] sample checks (partial-deg & zero const term): {checks} -- ALL PASSED")


def main():
    print("=== Computational Verification for IB/2009/P3/q1F ===")
    # Part 1: F[X] is a PID
    test_part1_finite_field(2, max_deg_div=4, max_deg_ideal=3, max_deg_uniq=3)
    test_part1_finite_field(3, max_deg_div=3, max_deg_ideal=2, max_deg_uniq=2)
    test_part1_finite_field("F4", max_deg_div=2, max_deg_ideal=2, max_deg_uniq=2)
    test_part1_finite_field(5, max_deg_div=2, max_deg_ideal=2, max_deg_uniq=1)
    test_part1_rationals()
    test_non_field_contrast_Z_X()

    # Part 2: (X, Y) in F[X, Y] is not principal
    test_part2_bivariate(2, max_dx=2, max_dy=2)
    test_part2_bivariate(3, max_dx=1, max_dy=1)
    test_part2_bivariate("F4", max_dx=1, max_dy=1)
    test_part2_bivariate(5, max_dx=1, max_dy=1)
    test_part2_rationals()
    print("=== ALL VERIFICATION CHECKS PASSED ===")


if __name__ == "__main__":
    main()
