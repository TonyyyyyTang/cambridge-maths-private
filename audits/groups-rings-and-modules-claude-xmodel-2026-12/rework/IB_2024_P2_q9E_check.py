#!/usr/bin/env python3
"""Computational verification for IB/2024/P2/q9E.

Verifies:
(a)
  1. For non-square integers d (positive and negative, squarefree and non-squarefree),
     monic division by X^2 - d in Z[X] identifies ker(Z[X] -> Z[sqrt(d)]) = (X^2 - d),
     whereas for square d = m^2, ker = (X - m) strictly contains (X^2 - d).
  2. Quotient ideal correspondence and finite generation in finite quotients Z/mZ.
(b)
  3. R = {f in K[X,Y] : c_{0j} = c_{j0} = 0 for all j > 0} equals K + XY*K[X,Y]
     and is closed under 0, 1, subtraction, and multiplication over Q, F_2, F_3.
  4. For I_n = (XY, XY^2, ..., XY^n)_R, exact linear algebra over Q, F_2, and F_3
     confirms XY^{n+1} is NOT in I_n (so I_1 < I_2 < I_3 < ... is strictly ascending
     and R is NOT Noetherian).
  5. For M = XY*K[X,Y], dim_K((M/M^2)_{<= (D, D)}) = 2D - 1 grows unboundedly with D.
"""

from __future__ import annotations

import math
import random
from fractions import Fraction


# ---------------------------------------------------------------------------
# Part (a): Z[X] -> Z[sqrt(d)]
# ---------------------------------------------------------------------------

def trim_poly(p: list[int]) -> list[int]:
    out = list(p)
    while out and out[-1] == 0:
        out.pop()
    return out


def divmod_by_x2_minus_d(f: list[int], d: int) -> tuple[list[int], list[int]]:
    """Exact polynomial division of f(X) in Z[X] by monic X^2 - d.

    Polynomials are represented as coefficient lists [a_0, a_1, ..., a_n].
    Returns (q, r) with f(X) = q(X)*(X^2 - d) + r(X) and deg(r) < 2.
    """
    rem = list(f)
    n = len(rem) - 1
    if n < 2:
        return [], trim_poly(rem)
    q = [0] * (n - 1)
    for k in range(n, 1, -1):
        coeff = rem[k]
        q[k - 2] = coeff
        rem[k] = 0
        rem[k - 2] += coeff * d
    return trim_poly(q), trim_poly(rem[:2])


def eval_z_sqrt_d(f: list[int], d: int) -> tuple[int, int]:
    """Evaluate f(sqrt(d)) = A + B*sqrt(d) as exact integer pair (A, B)."""
    a_part = 0
    b_part = 0
    d_pow = 1
    for i, coeff in enumerate(f):
        if i % 2 == 0:
            a_part += coeff * d_pow
        else:
            b_part += coeff * d_pow
            d_pow *= d
    return a_part, b_part


def poly_mul(p: list[int], q: list[int]) -> list[int]:
    if not p or not q:
        return []
    res = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return trim_poly(res)


def poly_add(p: list[int], q: list[int]) -> list[int]:
    n = max(len(p), len(q))
    res = [0] * n
    for i in range(n):
        res[i] = (p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
    return trim_poly(res)


def test_part_a_kernel() -> None:
    rng = random.Random(2024)
    non_squares = [-9, -7, -5, -4, -3, -2, -1, 2, 3, 5, 6, 7, 8, 10, 12]
    for d in non_squares:
        # Check d is genuinely non-square
        assert d < 0 or math.isqrt(d) ** 2 != d
        # Test random polynomials + explicit multiples of X^2 - d
        for _ in range(50):
            deg = rng.randint(0, 8)
            f = [rng.randint(-5, 5) for _ in range(deg + 1)]
            q, r = divmod_by_x2_minus_d(f, d)
            reconstructed = poly_add(poly_mul(q, [-d, 0, 1]), r)
            assert reconstructed == trim_poly(f)
            a, b = eval_z_sqrt_d(f, d)
            r0 = r[0] if len(r) > 0 else 0
            r1 = r[1] if len(r) > 1 else 0
            assert (a, b) == (r0, r1)
            # Since d is non-square, f(sqrt(d)) = 0 in C iff a == 0 and b == 0 iff r == 0
            val_c = complex(a, 0) + complex(b, 0) * (
                complex(math.sqrt(d), 0) if d > 0 else complex(0, math.sqrt(-d))
            )
            if abs(val_c) < 1e-12:
                assert a == 0 and b == 0 and r == []
        # Also test exact multiples of X^2 - d
        for _ in range(20):
            q_in = [rng.randint(-4, 4) for _ in range(rng.randint(1, 5))]
            f = poly_mul(q_in, [-d, 0, 1])
            q, r = divmod_by_x2_minus_d(f, d)
            assert r == [] and q == trim_poly(q_in)
            assert eval_z_sqrt_d(f, d) == (0, 0)

    # Contrast: for square integers d = m^2, X - m is in ker(phi) \ (X^2 - d)
    for m in [0, 1, 2, 3]:
        d = m * m
        f = [-m, 1]  # X - m
        a, b = eval_z_sqrt_d(f, d)
        assert a + b * m == 0  # vanishes at sqrt(d) = m
        _, r = divmod_by_x2_minus_d(f, d)
        assert r != []  # NOT divisible by X^2 - d

    print(
        f"[PASS] Part (a): verified monic division and ker(Z[X] -> Z[sqrt(d)]) = (X^2 - d) "
        f"for {len(non_squares)} non-square d (including negative -9, -4 and non-squarefree 8, 12; "
        f"and failure for square d = 0, 1, 4, 9)."
    )


def test_part_a_quotient_correspondence() -> None:
    """Verify ideal correspondence J <-> pi^{-1}(J) and ACC in Z/mZ (including m=1 zero ring)."""
    for m in [1, 6, 12, 24, 30, 36]:
        # All ideals of Z/mZ correspond to divisors d | m via J_d = dZ / mZ
        divisors = [d for d in range(1, m + 1) if m % d == 0]
        ideals_quot: list[frozenset[int]] = []
        for d in divisors:
            J = frozenset((k * d) % m for k in range(m))
            # Check J is an ideal of Z/mZ
            assert 0 in J
            for a in J:
                for b in J:
                    assert (a - b) % m in J
                for r in range(m):
                    assert (r * a) % m in J
            # Preimage in Z restricted to [0..2m-1]: {x : x mod m in J} == dZ cap [0..2m-1]
            preimage = {x for x in range(2 * m) if (x % m) in J}
            expected_preimage = {x for x in range(2 * m) if x % d == 0}
            assert preimage == expected_preimage
            # Surjectivity recovery pi(pi^{-1}(J)) = J
            assert frozenset(x % m for x in preimage) == J
            ideals_quot.append(J)
        assert len(set(ideals_quot)) == len(divisors)
        # Verify maximal strict ascending chain length equals number of prime factors with multiplicity + 1
        # (and every chain stabilizes).
        max_len = 1
        # DP on divisor poset: d1Z/mZ subseteq d2Z/mZ iff d2 | d1
        chain_len: dict[int, int] = {}
        for d in sorted(divisors):
            best = 1
            for d2 in divisors:
                if d2 < d and d % d2 == 0:
                    best = max(best, 1 + chain_len[d2])
            chain_len[d] = best
            max_len = max(max_len, best)
        # Count prime factors of m with multiplicity
        tmp, omega = m, 0
        p = 2
        while p * p <= tmp:
            while tmp % p == 0:
                omega += 1
                tmp //= p
            p += 1
        if tmp > 1:
            omega += 1
        assert max_len == omega + 1
    print(
        "[PASS] Part (a): verified quotient ideal correspondence pi(pi^{-1}(J)) = J "
        "and finite chain lengths in Z/mZ for m in [1, 6, 12, 24, 30, 36]."
    )


# ---------------------------------------------------------------------------
# Part (b): Bivariate polynomials over Q and F_p
# ---------------------------------------------------------------------------

class Field:
    """Simple interface for Q (p=None) or F_p (prime p)."""

    def __init__(self, p: int | None) -> None:
        self.p = p
        self.name = "Q" if p is None else f"F_{p}"

    def zero(self):
        return Fraction(0) if self.p is None else 0

    def one(self):
        return Fraction(1) if self.p is None else 1

    def of_int(self, n: int):
        return Fraction(n) if self.p is None else (n % self.p)

    def add(self, a, b):
        return a + b if self.p is None else (a + b) % self.p

    def sub(self, a, b):
        return a - b if self.p is None else (a - b) % self.p

    def mul(self, a, b):
        return a * b if self.p is None else (a * b) % self.p

    def inv(self, a):
        assert a != self.zero()
        return Fraction(1, a) if self.p is None else pow(a, -1, self.p)


Poly2 = dict[tuple[int, int], object]


def clean_poly2(f: Poly2, K: Field) -> Poly2:
    z = K.zero()
    return {mon: c for mon, c in f.items() if c != z}


def add_poly2(f: Poly2, g: Poly2, K: Field) -> Poly2:
    out = dict(f)
    for mon, c in g.items():
        out[mon] = K.add(out.get(mon, K.zero()), c)
    return clean_poly2(out, K)


def sub_poly2(f: Poly2, g: Poly2, K: Field) -> Poly2:
    out = dict(f)
    for mon, c in g.items():
        out[mon] = K.sub(out.get(mon, K.zero()), c)
    return clean_poly2(out, K)


def mul_poly2(f: Poly2, g: Poly2, K: Field) -> Poly2:
    out: Poly2 = {}
    for (i1, j1), c1 in f.items():
        for (i2, j2), c2 in g.items():
            mon = (i1 + i2, j1 + j2)
            out[mon] = K.add(out.get(mon, K.zero()), K.mul(c1, c2))
    return clean_poly2(out, K)


def in_R_by_def(f: Poly2) -> bool:
    """Check membership via the question's definition: c_{0j} = c_{j0} = 0 for j > 0."""
    for (i, j) in f:
        if (i == 0 and j > 0) or (j == 0 and i > 0):
            return False
    return True


def in_R_by_char(f: Poly2) -> bool:
    """Check membership via R = K + XY*K[X,Y]."""
    for (i, j) in f:
        if (i, j) != (0, 0) and not (i >= 1 and j >= 1):
            return False
    return True


def random_R_poly(K: Field, rng: random.Random, max_deg: int = 4) -> Poly2:
    f: Poly2 = {}
    if rng.random() < 0.7:
        f[(0, 0)] = K.of_int(rng.randint(-3, 3))
    for i in range(1, max_deg + 1):
        for j in range(1, max_deg + 1):
            if rng.random() < 0.35:
                f[(i, j)] = K.of_int(rng.randint(-3, 3))
    return clean_poly2(f, K)


def rref_rank_and_membership(rows: list[list], target: list, K: Field) -> tuple[int, bool]:
    """Compute rank of matrix `rows` and test whether `target` lies in its row space."""
    if not rows:
        return 0, all(x == K.zero() for x in target)
    ncols = len(target)
    mat = [list(r) for r in rows]
    pivot_cols: list[int] = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(mat)):
            if mat[i][c] != K.zero():
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv_p = K.inv(mat[r][c])
        mat[r] = [K.mul(x, inv_p) for x in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][c] != K.zero():
                factor = mat[i][c]
                mat[i] = [K.sub(mat[i][j], K.mul(factor, mat[r][j])) for j in range(ncols)]
        pivot_cols.append(c)
        r += 1

    # Reduce target using pivot rows
    t = list(target)
    for row_idx, c in enumerate(pivot_cols):
        if t[c] != K.zero():
            factor = t[c]
            t = [K.sub(t[j], K.mul(factor, mat[row_idx][j])) for j in range(ncols)]
    in_span = all(x == K.zero() for x in t)
    return len(pivot_cols), in_span


def test_part_b_subring_and_non_noetherian() -> None:
    rng = random.Random(202409)
    for K in [Field(None), Field(2), Field(3), Field(5)]:
        # 1. Subring checks
        zero_p: Poly2 = {}
        one_p: Poly2 = {(0, 0): K.one()}
        assert in_R_by_def(zero_p) and in_R_by_char(zero_p)
        assert in_R_by_def(one_p) and in_R_by_char(one_p)
        for _ in range(100):
            f = random_R_poly(K, rng, max_deg=4)
            g = random_R_poly(K, rng, max_deg=4)
            assert in_R_by_def(f) == in_R_by_char(f) == True
            assert in_R_by_def(sub_poly2(f, g, K))
            assert in_R_by_def(add_poly2(f, g, K))
            assert in_R_by_def(mul_poly2(f, g, K))

        # 2. Strict chain I_1 < I_2 < ... < I_6 via exact linear algebra
        # For each n in 1..6, build all monomial multiples m * (X Y^k) for m in R
        # (with exponents <= max_m) and 1 <= k <= n, and verify:
        #   - X Y^k IS in I_n for 1 <= k <= n
        #   - X Y^{n+1} is NOT in I_n
        for n in range(1, 7):
            max_x = 4
            max_y = n + 3
            # Index all monomials in bi-degree box [0..max_x] x [0..max_y]
            mons = [(i, j) for i in range(max_x + 1) for j in range(max_y + 1)]
            mon_idx = {m: idx for idx, m in enumerate(mons)}

            # R-monomials: (0,0) and (a,b) with a >= 1, b >= 1
            r_mons = [(0, 0)] + [
                (a, b) for a in range(1, max_x) for b in range(1, max_y)
            ]
            rows = []
            for k in range(1, n + 1):
                for a, b in r_mons:
                    prod = (a + 1, b + k)
                    if prod in mon_idx:
                        row = [K.zero()] * len(mons)
                        row[mon_idx[prod]] = K.one()
                        rows.append(row)

            # Check XY^1 .. XY^n are in I_n
            for k in range(1, n + 1):
                tgt = [K.zero()] * len(mons)
                tgt[mon_idx[(1, k)]] = K.one()
                _, in_span = rref_rank_and_membership(rows, tgt, K)
                assert in_span, f"XY^{k} should be in I_{n} over {K.name}"

            # Check XY^{n+1} is NOT in I_n
            tgt_next = [K.zero()] * len(mons)
            tgt_next[mon_idx[(1, n + 1)]] = K.one()
            _, in_span_next = rref_rank_and_membership(rows, tgt_next, K)
            assert not in_span_next, f"XY^{n+1} should NOT be in I_{n} over {K.name}"

        # 3. Verify M / M^2 dimension in bi-degree box [1..D] x [1..D] equals 2D - 1
        for D in range(1, 8):
            m_mons = [(i, j) for i in range(1, D + 1) for j in range(1, D + 1)]
            m2_mons = set()
            for i1, j1 in m_mons:
                for i2, j2 in m_mons:
                    if i1 + i2 <= D and j1 + j2 <= D:
                        m2_mons.add((i1 + i2, j1 + j2))
            expected_m2 = {(i, j) for i in range(2, D + 1) for j in range(2, D + 1)}
            assert m2_mons == expected_m2
            quot_dim = len(m_mons) - len(m2_mons)
            assert quot_dim == 2 * D - 1

        print(
            f"[PASS] Part (b) over {K.name}: subring axioms (100 random pairs), "
            f"strict chain I_1 < ... < I_6 (XY^(n+1) not in I_n), "
            f"and dim(M/M^2 in [1..D]^2) = 2D - 1 for D=1..7."
        )


if __name__ == "__main__":
    test_part_a_kernel()
    test_part_a_quotient_correspondence()
    test_part_b_subring_and_non_noetherian()
    print("ALL CHECKS PASSED.")
