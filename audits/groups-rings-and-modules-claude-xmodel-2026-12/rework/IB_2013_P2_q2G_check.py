#!/usr/bin/env python3
"""Computational verification for IB/2013/P2/q2G.

Verifies:
1. Z[i] is a Euclidean domain with norm N(a + bi) = a^2 + b^2
   (exhaustive check over a grid of Gaussian integers).
2. Every finitely generated ideal in Z[i] is principal via the
   Euclidean algorithm (explicit Bezout certificates + divisibility).
3. Ascending chains of ideals in Z[i] stabilize because proper
   divisors strictly decrease the norm N(d) >= 1.
"""

from __future__ import annotations


class GaussInt:
    """Exact Gaussian integer a + b*i."""

    __slots__ = ("a", "b")

    def __init__(self, a: int, b: int = 0) -> None:
        self.a = int(a)
        self.b = int(b)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, GaussInt):
            return NotImplemented
        return self.a == other.a and self.b == other.b

    def __hash__(self) -> int:
        return hash((self.a, self.b))

    def __repr__(self) -> str:
        return f"({self.a}{self.b:+d}i)"

    def __add__(self, other: GaussInt) -> GaussInt:
        return GaussInt(self.a + other.a, self.b + other.b)

    def __sub__(self, other: GaussInt) -> GaussInt:
        return GaussInt(self.a - other.a, self.b - other.b)

    def __neg__(self) -> GaussInt:
        return GaussInt(-self.a, -self.b)

    def __mul__(self, other: GaussInt) -> GaussInt:
        return GaussInt(
            self.a * other.a - self.b * other.b,
            self.a * other.b + self.b * other.a,
        )

    def conj(self) -> GaussInt:
        return GaussInt(self.a, -self.b)

    def norm(self) -> int:
        return self.a * self.a + self.b * self.b

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0


def nearest_int(num: int, den: int) -> int:
    """Return an integer q minimizing |num/den - q| (so |num - q*den| <= den/2)."""
    assert den > 0
    # Floor of (2*num + den) / (2*den)
    return (2 * num + den) // (2 * den)


def divmod_gauss(alpha: GaussInt, beta: GaussInt) -> tuple[GaussInt, GaussInt]:
    """Euclidean division in Z[i]: alpha = q * beta + r with N(r) <= N(beta)/2 < N(beta)."""
    assert not beta.is_zero()
    num = alpha * beta.conj()
    den = beta.norm()
    q = GaussInt(nearest_int(num.a, den), nearest_int(num.b, den))
    r = alpha - q * beta
    return q, r


def divides(d: GaussInt, x: GaussInt) -> bool:
    if d.is_zero():
        return x.is_zero()
    _, r = divmod_gauss(x, d)
    return r.is_zero()


def xgcd_gauss(alpha: GaussInt, beta: GaussInt) -> tuple[GaussInt, GaussInt, GaussInt]:
    """Return (g, u, v) such that g = u*alpha + v*beta and g generates (alpha, beta)."""
    r0, r1 = alpha, beta
    u0, u1 = GaussInt(1), GaussInt(0)
    v0, v1 = GaussInt(0), GaussInt(1)
    while not r1.is_zero():
        q, r2 = divmod_gauss(r0, r1)
        r0, r1 = r1, r2
        u0, u1 = u1, u0 - q * u1
        v0, v1 = v1, v0 - q * v1
    return r0, u0, v0


def ideal_generator(gens: list[GaussInt]) -> tuple[GaussInt, list[GaussInt]]:
    """Compute d and Bezout coeffs c_j with sum c_j * gens[j] = d and d | gens[j]."""
    if not gens:
        return GaussInt(0), []
    d = gens[0]
    coeffs = [GaussInt(1)]
    for g in gens[1:]:
        new_d, u, v = xgcd_gauss(d, g)
        coeffs = [u * c for c in coeffs] + [v]
        d = new_d
    return d, coeffs


def test_euclidean_division() -> None:
    count = 0
    max_ratio_num = 0
    max_ratio_den = 1
    for a in range(-10, 11):
        for b in range(-10, 11):
            alpha = GaussInt(a, b)
            for c in range(-5, 6):
                for d in range(-5, 6):
                    if c == 0 and d == 0:
                        continue
                    beta = GaussInt(c, d)
                    q, r = divmod_gauss(alpha, beta)
                    assert alpha == q * beta + r
                    assert r.is_zero() or r.norm() < beta.norm()
                    # Sharp bound for Z[i]: N(r) <= (1/2) N(beta)
                    assert 2 * r.norm() <= beta.norm()
                    if r.norm() * max_ratio_den > max_ratio_num * beta.norm():
                        max_ratio_num = r.norm()
                        max_ratio_den = beta.norm()
                    count += 1
    print(
        f"[PASS] Euclidean division in Z[i]: {count} pairs checked; "
        f"all satisfy N(r) <= (1/2) N(beta) < N(beta) "
        f"(max N(r)/N(beta) = {max_ratio_num}/{max_ratio_den})."
    )


def test_pid_property() -> None:
    test_ideals = [
        [GaussInt(0), GaussInt(0)],
        [GaussInt(5), GaussInt(2, 1)],
        [GaussInt(6), GaussInt(3, 3), GaussInt(9, -3)],
        [GaussInt(11, 3), GaussInt(1, 8), GaussInt(4, -7)],
        [GaussInt(13), GaussInt(5, 1), GaussInt(2, 3)],
        [GaussInt(25, 0), GaussInt(10, 15), GaussInt(7, 24)],
        [GaussInt(14, 6), GaussInt(10, -2), GaussInt(6, 18), GaussInt(4, 4)],
    ]
    for gens in test_ideals:
        d, coeffs = ideal_generator(gens)
        # Verify d in (gens) via Bezout identity
        combo = GaussInt(0)
        for c, g in zip(coeffs, gens):
            combo = combo + c * g
        assert combo == d, f"Bezout failed for {gens}"
        # Verify (gens) subseteq (d)
        for g in gens:
            assert divides(d, g), f"{d} does not divide {g}"
        # Verify minimal nonzero norm property among small Z[i]-combinations
        if not d.is_zero():
            for g in gens:
                if not g.is_zero():
                    assert d.norm() <= g.norm()
    print(f"[PASS] PID generator + Bezout verification on {len(test_ideals)} ideals in Z[i].")


def test_acc_chains() -> None:
    # Build several ascending chains of ideals by repeatedly adjoining new elements,
    # including a chain starting at the zero ideal (0) (boundary case).
    chains = [
        [GaussInt(0, 0), GaussInt(0, 0), GaussInt(6, 0), GaussInt(3, 3), GaussInt(1, 1)],
        [GaussInt(60, 0), GaussInt(30, 30), GaussInt(15, 5), GaussInt(3, 1), GaussInt(2, 1)],
        [GaussInt(16, 16), GaussInt(8, 0), GaussInt(4, 4), GaussInt(2, 2), GaussInt(2, 0), GaussInt(1, 1)],
        [GaussInt(25, 0), GaussInt(15, 20), GaussInt(7, 1), GaussInt(1, 2)],
    ]
    units = {GaussInt(1, 0), GaussInt(-1, 0), GaussInt(0, 1), GaussInt(0, -1)}
    for idx, seq in enumerate(chains, 1):
        gens: list[GaussInt] = []
        prev_d: GaussInt | None = None
        norms: list[int] = []
        for x in seq:
            gens.append(x)
            d, _ = ideal_generator(gens)
            norms.append(d.norm())
            if prev_d is not None:
                # I_{k-1} subseteq I_k means d | prev_d
                assert divides(d, prev_d)
                if not prev_d.is_zero():
                    assert not d.is_zero()
                    assert d.norm() <= prev_d.norm()
                    # Equal norm iff associate (same ideal)
                    q, r = divmod_gauss(prev_d, d)
                    assert r.is_zero()
                    same_ideal = divides(prev_d, d)
                    assert same_ideal == (d.norm() == prev_d.norm())
                    assert same_ideal == (q in units)
            prev_d = d
        print(f"[PASS] Ascending chain #{idx} generator norms: {norms} (once non-zero, monotone non-increasing and >= 1).")


if __name__ == "__main__":
    test_euclidean_division()
    test_pid_property()
    test_acc_chains()
    print("ALL CHECKS PASSED.")
