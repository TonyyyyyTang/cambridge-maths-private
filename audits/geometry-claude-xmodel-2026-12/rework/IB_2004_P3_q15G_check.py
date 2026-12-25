#!/usr/bin/env python3
"""Independent pure-Python verification for IB/2004/P3/q15G (Spherical Pythagoras & lambda -> 0 limit)."""

import math
import random
from decimal import Decimal, getcontext

# Set high precision for the lambda -> 0 asymptotic checks
getcontext().prec = 60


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


def random_so3(rng):
    """Generate a random rotation matrix in SO(3) via unit quaternion."""
    while True:
        q = [rng.gauss(0.0, 1.0) for _ in range(4)]
        n = math.sqrt(sum(x * x for x in q))
        if n > 1e-12:
            w, x, y, z = (v / n for v in q)
            break
    return (
        (1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)),
        (2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)),
        (2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)),
    )


def mat_vec(R, v):
    return (dot(R[0], v), dot(R[1], v), dot(R[2], v))


def simpson_arc_length(curve_deriv, t0, t1, n=2000):
    """Composite Simpson's rule for Euclidean arc length of a curve in R^3."""
    assert n % 2 == 0
    h = (t1 - t0) / n
    total = norm(curve_deriv(t0)) + norm(curve_deriv(t1))
    for k in range(1, n):
        t = t0 + k * h
        w = 4.0 if k % 2 == 1 else 2.0
        total += w * norm(curve_deriv(t))
    return total * h / 3.0


def verify_spherical_pythagoras():
    rng = random.Random(20040315)
    max_cos_err = 0.0
    max_orth_err = 0.0
    max_len_err = 0.0

    # Test deterministic special cases (acute, right-leg, obtuse) + 500 random cases
    special_pairs = [
        (0.5, 0.7),
        (math.pi / 2, 0.3),
        (0.8, math.pi / 2),
        (math.pi / 2, math.pi / 2),
        (2.1, 0.6),
        (2.4, 2.7),
        (1e-4, 2e-4),
        (math.pi - 1e-3, math.pi - 2e-3),
    ]
    random_pairs = [
        (rng.uniform(1e-4, math.pi - 1e-4), rng.uniform(1e-4, math.pi - 1e-4))
        for _ in range(500)
    ]

    for idx, (a, b) in enumerate(special_pairs + random_pairs):
        R = random_so3(rng)
        C = mat_vec(R, (0.0, 0.0, 1.0))
        uA = mat_vec(R, (1.0, 0.0, 0.0))
        uB = mat_vec(R, (0.0, 1.0, 0.0))

        # Verify orthonormal frame
        max_orth_err = max(
            max_orth_err,
            abs(norm(C) - 1.0),
            abs(norm(uA) - 1.0),
            abs(norm(uB) - 1.0),
            abs(dot(C, uA)),
            abs(dot(C, uB)),
            abs(dot(uA, uB)),
        )

        # Vertices A and B at distances b and a along orthogonal great circles from C
        A = tuple(math.cos(b) * C[i] + math.sin(b) * uA[i] for i in range(3))
        B = tuple(math.cos(a) * C[i] + math.sin(a) * uB[i] for i in range(3))

        # Check A, B lie on S^2 and are neither equal nor antipodal
        assert abs(norm(A) - 1.0) < 1e-14
        assert abs(norm(B) - 1.0) < 1e-14
        ab_dot = dot(A, B)
        assert -1.0 < ab_dot < 1.0

        c = math.acos(ab_dot)
        cos_err = abs(math.cos(c) - math.cos(a) * math.cos(b))
        max_cos_err = max(max_cos_err, cos_err)

        # For the first 20 triangles, also check great-circle arc lengths numerically
        if idx < 20:
            # Great-circle arc from A to B: gamma(s) = cos(s) A + sin(s) u_AB, s in [0, c]
            proj = tuple(B[i] - ab_dot * A[i] for i in range(3))
            pnorm = norm(proj)
            uAB = tuple(proj[i] / pnorm for i in range(3))
            L_AB = simpson_arc_length(
                lambda s: tuple(-math.sin(s) * A[i] + math.cos(s) * uAB[i] for i in range(3)),
                0.0,
                c,
                n=400,
            )
            max_len_err = max(max_len_err, abs(L_AB - c))

            # Verify a non-great-circle curve on S^2 joining A and B has strictly greater length
            w_perp = cross(A, uAB)
            eps = 0.15

            def perturbed_deriv(s):
                # gamma(s) = normalized(cos(s) A + sin(s) uAB + eps * sin(pi*s/c) * w_perp)
                g0 = tuple(math.cos(s) * A[i] + math.sin(s) * uAB[i] for i in range(3))
                dg0 = tuple(-math.sin(s) * A[i] + math.cos(s) * uAB[i] for i in range(3))
                f = eps * math.sin(math.pi * s / c)
                df = eps * (math.pi / c) * math.cos(math.pi * s / c)
                r = tuple(g0[i] + f * w_perp[i] for i in range(3))
                dr = tuple(dg0[i] + df * w_perp[i] for i in range(3))
                rn = norm(r)
                rdot = dot(r, dr)
                return tuple((dr[i] * rn - r[i] * rdot / rn) / (rn * rn) for i in range(3))

            L_pert = simpson_arc_length(perturbed_deriv, 0.0, c, n=400)
            assert L_pert > c + 1e-6, f"Perturbed curve not strictly longer: {L_pert} vs {c}"

    print(f"[PASS] Spherical Pythagoras verified on {len(special_pairs) + len(random_pairs)} triangles")
    print(f"       max |cos(c) - cos(a)cos(b)| = {max_cos_err:.3e}")
    print(f"       max frame orthonormality err = {max_orth_err:.3e}")
    print(f"       max numerical arc-length err = {max_len_err:.3e}")
    assert max_cos_err < 1e-14
    assert max_orth_err < 1e-14
    assert max_len_err < 1e-12


def dec_cos(x: Decimal) -> Decimal:
    """High-precision cosine via Taylor series (for |x| <= 4)."""
    x2 = x * x
    term = Decimal(1)
    total = term
    k = 0
    eps = Decimal(10) ** (-55)
    while abs(term) > eps:
        k += 2
        term = -term * x2 / Decimal((k - 1) * k)
        total += term
    return total


def dec_sin(x: Decimal) -> Decimal:
    """High-precision sine via Taylor series (for |x| <= 4)."""
    x2 = x * x
    term = x
    total = term
    k = 1
    eps = Decimal(10) ** (-55)
    while abs(term) > eps:
        k += 2
        term = -term * x2 / Decimal((k - 1) * k)
        total += term
    return total


def dec_acos_near_one(y: Decimal) -> Decimal:
    """High-precision arccos(y) for y in (0, 1) via Newton's method on cos(c) = y."""
    # Initial guess from sqrt(2*(1 - y))
    c = (Decimal(2) * (Decimal(1) - y)).sqrt()
    eps = Decimal(10) ** (-52)
    for _ in range(30):
        f = dec_cos(c) - y
        df = -dec_sin(c)
        step = f / df
        c -= step
        if abs(step) < eps:
            break
    return c


def verify_small_lambda_limit():
    test_cases = [
        (Decimal("0.7"), Decimal("1.1")),
        (Decimal("1.5"), Decimal("2.3")),
        (Decimal("1.57079632679489661923"), Decimal("0.4")),
        (Decimal("2.5"), Decimal("2.8")),
    ]
    lambdas = [Decimal(10) ** (-k) for k in range(1, 11)]

    print("[CHECK] High-precision (60-digit Decimal) lambda -> 0+ asymptotic convergence:")
    for a, b in test_cases:
        a2_plus_b2 = a * a + b * b
        euclid_hyp = a2_plus_b2.sqrt()
        expected_c4 = -(a * a * b * b) / Decimal(3)

        prev_err = None
        for lam in lambdas:
            rhs = dec_cos(lam * a) * dec_cos(lam * b)
            c_lam = dec_acos_near_one(rhs)
            # Confirm spherical hypotenuse is strictly smaller than Euclidean hypotenuse
            assert c_lam < lam * euclid_hyp
            ratio_sq = (c_lam / lam) ** 2
            err = abs(ratio_sq - a2_plus_b2)
            if prev_err is not None:
                # Error should shrink by ~100x per decade in lambda (O(lambda^2))
                assert err < prev_err / Decimal("90")
            prev_err = err

            # Check exact O(lambda^4) term at lam = 1e-8
            if lam == Decimal("1e-8"):
                coeff = (c_lam * c_lam - lam * lam * a2_plus_b2) / (lam ** 4)
                coeff_err = abs(coeff - expected_c4)
                assert coeff_err < Decimal("1e-13"), f"coeff mismatch: {coeff} vs {expected_c4}"

        # Final check at lam = 1e-10
        rhs = dec_cos(lambdas[-1] * a) * dec_cos(lambdas[-1] * b)
        c_lam = dec_acos_near_one(rhs)
        ratio = c_lam / lambdas[-1]
        ratio_err = abs(ratio - euclid_hyp)
        coeff = (c_lam * c_lam - (lambdas[-1] ** 2) * a2_plus_b2) / (lambdas[-1] ** 4)
        coeff_err = abs(coeff - expected_c4)
        assert ratio_err < Decimal("1e-18")
        assert coeff_err < Decimal("1e-17")
        print(
            f"  (a={a:.4f}, b={b:.4f}): at lam=1e-10, "
            f"|c(lam)/lam - sqrt(a^2+b^2)| = {ratio_err:.3e}, "
            f"|O(lam^4) coeff - (-a^2 b^2/3)| = {coeff_err:.3e}"
        )

    print("[PASS] All lambda -> 0+ asymptotic checks passed.")


if __name__ == "__main__":
    verify_spherical_pythagoras()
    verify_small_lambda_limit()
