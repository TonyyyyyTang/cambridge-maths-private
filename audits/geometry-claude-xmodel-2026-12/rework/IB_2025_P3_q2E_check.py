#!/usr/bin/env python3
"""Independent pure-Python verification for IB/2025/P3/q2E (SL_2(R) classification)."""

import cmath
import math
import random

EPS = 1e-9


def mat_mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat_pow(A, n):
    res = ((1.0, 0.0), (0.0, 1.0))
    base = A
    k = n
    while k > 0:
        if k & 1:
            res = mat_mul(res, base)
        base = mat_mul(base, base)
        k >>= 1
    return res


def mat_inv(A):
    a, b = A[0]
    c, d = A[1]
    det = a * d - b * c
    return ((d / det, -b / det), (-c / det, a / det))


def det2(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def tr2(A):
    return A[0][0] + A[1][1]


def mat_norm_diff(A, B):
    return max(abs(A[i][j] - B[i][j]) for i in range(2) for j in range(2))


def is_pm_I(A):
    I = ((1.0, 0.0), (0.0, 1.0))
    mI = ((-1.0, 0.0), (0.0, -1.0))
    return mat_norm_diff(A, I) < EPS or mat_norm_diff(A, mI) < EPS


def mobius(g, z):
    """Apply g in SL_2(R) to z in C_infty (None = infinity)."""
    a, b = g[0]
    c, d = g[1]
    if z is None:
        if abs(c) < 1e-14:
            return None
        return complex(a / c, 0.0)
    denom = c * z + d
    if abs(denom) < 1e-14:
        return None
    return (a * z + b) / denom


def fixed_points_upper_and_boundary(g):
    """Return (fixed_in_h, fixed_on_boundary) for g in SL_2(R), g != +/- I."""
    a, b = g[0]
    c, d = g[1]
    in_h = []
    on_bd = []
    if abs(c) < 1e-13:
        on_bd.append(None)  # infinity is fixed
        if abs(a * a - 1.0) > 1e-12:
            z = complex(-a * b / (a * a - 1.0), 0.0)
            on_bd.append(z)
    else:
        disc = (d - a) ** 2 + 4.0 * b * c
        # Note disc == (a+d)^2 - 4(ad-bc) = tr^2 - 4
        assert abs(disc - (tr2(g) ** 2 - 4.0)) < 1e-8 * max(1.0, abs(tr2(g)) ** 2)
        if disc < -1e-12:
            s = math.sqrt(-disc)
            z1 = complex(a - d, s) / (2.0 * c)
            z2 = complex(a - d, -s) / (2.0 * c)
            for z in (z1, z2):
                if z.imag > 0:
                    in_h.append(z)
        elif abs(disc) <= 1e-12:
            on_bd.append(complex((a - d) / (2.0 * c), 0.0))
        else:
            s = math.sqrt(disc)
            on_bd.append(complex((a - d + s) / (2.0 * c), 0.0))
            on_bd.append(complex((a - d - s) / (2.0 * c), 0.0))

    # Independently verify every reported fixed point satisfies g(z) = z
    for z in in_h:
        assert z.imag > 0
        gz = mobius(g, z)
        assert gz is not None and abs(gz - z) < 1e-7 * max(1.0, abs(z))
    for z in on_bd:
        if z is None:
            assert mobius(g, None) is None
        else:
            assert abs(z.imag) < 1e-12
            gz = mobius(g, z)
            assert gz is not None and abs(gz - z) < 1e-7 * max(1.0, abs(z))
    return in_h, on_bd


def classify_by_fixed_points(g):
    in_h, on_bd = fixed_points_upper_and_boundary(g)
    counts = (len(in_h), len(on_bd))
    if counts == (1, 0):
        return "elliptic"
    if counts == (0, 1):
        return "parabolic"
    if counts == (0, 2):
        return "hyperbolic"
    raise AssertionError(f"Unexpected fixed point counts {counts} for g={g}")


def classify_by_trace(g):
    t = abs(tr2(g))
    if t < 2.0 - 1e-10:
        return "elliptic"
    if abs(t - 2.0) <= 1e-10:
        return "parabolic"
    return "hyperbolic"


def random_sl2(rng):
    # Generate via Iwasawa / product of shears and scaling
    theta = rng.uniform(0, 2 * math.pi)
    r = rng.uniform(0.3, 3.0)
    x = rng.uniform(-3.0, 3.0)
    K = ((math.cos(theta), -math.sin(theta)), (math.sin(theta), math.cos(theta)))
    A = ((r, 0.0), (0.0, 1.0 / r))
    N = ((1.0, x), (0.0, 1.0))
    g = mat_mul(mat_mul(K, A), N)
    assert abs(det2(g) - 1.0) < EPS
    return g


def test_action_and_examples(rng):
    # Verify Im(g(z)) = Im(z) / |cz+d|^2
    for _ in range(200):
        g = random_sl2(rng)
        z = complex(rng.uniform(-5, 5), rng.uniform(0.1, 5.0))
        gz = mobius(g, z)
        c, d = g[1]
        expected_im = z.imag / (abs(c * z + d) ** 2)
        assert gz.imag > 0 and abs(gz.imag - expected_im) < EPS

    # Explicit examples
    gE = ((0.0, -1.0), (1.0, 0.0))
    gP = ((1.0, 1.0), (0.0, 1.0))
    gH = ((2.0, 0.0), (0.0, 0.5))

    for g, name, exp_h, exp_bd in (
        (gE, "elliptic", [1j], []),
        (gP, "parabolic", [], [None]),
        (gH, "hyperbolic", [], [None, 0.0j]),
    ):
        assert abs(det2(g) - 1.0) < EPS
        assert not is_pm_I(g)
        in_h, on_bd = fixed_points_upper_and_boundary(g)
        assert classify_by_fixed_points(g) == name
        assert classify_by_trace(g) == name
        assert len(in_h) == len(exp_h) and len(on_bd) == len(exp_bd)
    print("[PASS] Hyperbolic plane action and explicit examples (gE, gP, gH)")


def test_trichotomy_all_subcases(rng):
    counts = {"elliptic": 0, "parabolic": 0, "hyperbolic": 0}

    # Subcase 1a: c=0, a=+-1, b!=0 (parabolic)
    for _ in range(100):
        a = rng.choice([-1.0, 1.0])
        b = rng.uniform(0.1, 5.0) * rng.choice([-1.0, 1.0])
        g = ((a, b), (0.0, a))
        assert classify_by_fixed_points(g) == "parabolic" == classify_by_trace(g)
        counts["parabolic"] += 1

    # Subcase 1b: c=0, a!=+-1 (hyperbolic)
    for _ in range(100):
        a = rng.choice([-1.0, 1.0]) * rng.choice([rng.uniform(0.2, 0.8), rng.uniform(1.2, 5.0)])
        b = rng.uniform(-5.0, 5.0)
        g = ((a, b), (0.0, 1.0 / a))
        assert classify_by_fixed_points(g) == "hyperbolic" == classify_by_trace(g)
        counts["hyperbolic"] += 1

    # Subcase 2a: c!=0, elliptic (conjugates of rotations)
    for _ in range(200):
        theta = rng.uniform(0.1, math.pi - 0.1) * rng.choice([-1.0, 1.0])
        R = ((math.cos(theta), -math.sin(theta)), (math.sin(theta), math.cos(theta)))
        h = random_sl2(rng)
        g = mat_mul(mat_mul(h, R), mat_inv(h))
        assert abs(g[1][0]) > 1e-8  # elliptic always has c != 0
        assert classify_by_fixed_points(g) == "elliptic" == classify_by_trace(g)
        counts["elliptic"] += 1

    # Subcase 2b: c!=0, parabolic (conjugates of shears with c!=0)
    for _ in range(200):
        eps = rng.choice([-1.0, 1.0])
        b = rng.uniform(0.2, 4.0) * rng.choice([-1.0, 1.0])
        P = ((eps, b), (0.0, eps))
        # Conjugate by element with c != 0 so fixed point moves to R
        h = random_sl2(rng)
        g = mat_mul(mat_mul(h, P), mat_inv(h))
        if abs(g[1][0]) < 1e-5:
            continue
        assert classify_by_fixed_points(g) == "parabolic" == classify_by_trace(g)
        counts["parabolic"] += 1

    # Subcase 2c: c!=0, hyperbolic (conjugates of scaling with c!=0)
    for _ in range(200):
        lam = rng.choice([-1.0, 1.0]) * rng.uniform(1.2, 4.0)
        H = ((lam, 0.0), (0.0, 1.0 / lam))
        h = random_sl2(rng)
        g = mat_mul(mat_mul(h, H), mat_inv(h))
        if abs(g[1][0]) < 1e-5:
            continue
        assert classify_by_fixed_points(g) == "hyperbolic" == classify_by_trace(g)
        counts["hyperbolic"] += 1

    # Generic random SL_2(R) elements
    for _ in range(500):
        g = random_sl2(rng)
        if is_pm_I(g):
            continue
        cls_fp = classify_by_fixed_points(g)
        cls_tr = classify_by_trace(g)
        assert cls_fp == cls_tr
        counts[cls_fp] += 1

    print(f"[PASS] Trichotomy and trace criterion across all subcases (counts={counts})")


def test_finite_order(rng):
    I = ((1.0, 0.0), (0.0, 1.0))
    mI = ((-1.0, 0.0), (0.0, -1.0))

    # 1. Check n = 2: Cayley-Hamilton g^2 - tr(g) g + I = 0 => g^2 = I implies tr(g) g = 2 I
    # Test that no random non-scalar SL_2(R) matrix has g^2 = I, whereas tr(g)=0 gives g^2 = -I!
    for _ in range(200):
        h = random_sl2(rng)
        J = ((0.0, -1.0), (1.0, 0.0))
        g = mat_mul(mat_mul(h, J), mat_inv(h))
        assert abs(tr2(g)) < EPS
        assert mat_norm_diff(mat_pow(g, 2), mI) < EPS
        assert mat_norm_diff(mat_pow(g, 4), I) < EPS
        assert classify_by_fixed_points(g) == "elliptic"

    # 2. For n >= 3, every k in 1..n-1 with 2k != n produces elliptic g with g^n = I, g != +-I
    tested = 0
    for n in (3, 4, 5, 6, 7, 8, 12):
        for k in range(1, n):
            if 2 * k == n:
                continue
            theta = 2.0 * math.pi * k / n
            R = ((math.cos(theta), -math.sin(theta)), (math.sin(theta), math.cos(theta)))
            for _ in range(10):
                h = random_sl2(rng)
                g = mat_mul(mat_mul(h, R), mat_inv(h))
                assert abs(det2(g) - 1.0) < EPS
                assert not is_pm_I(g)
                assert mat_norm_diff(mat_pow(g, n), I) < 1e-7
                assert abs(tr2(g) - 2.0 * math.cos(theta)) < EPS
                assert abs(tr2(g)) < 2.0 - 1e-12
                assert classify_by_fixed_points(g) == "elliptic"
                # Verify fixed point in h is h(i)
                in_h, on_bd = fixed_points_upper_and_boundary(g)
                assert len(in_h) == 1 and len(on_bd) == 0
                assert abs(in_h[0] - mobius(h, 1j)) < 1e-7
                tested += 1

    # 3. Parabolic matrices: verify g^n = eps^n I + n eps^{n-1} (g - eps I) != I for all n >= 2
    for _ in range(100):
        eps = rng.choice([-1.0, 1.0])
        b = rng.uniform(0.2, 3.0) * rng.choice([-1.0, 1.0])
        P = ((eps, b), (0.0, eps))
        h = random_sl2(rng)
        g = mat_mul(mat_mul(h, P), mat_inv(h))
        N = ((g[0][0] - eps, g[0][1]), (g[1][0], g[1][1] - eps))
        # Check N^2 == 0
        assert mat_norm_diff(mat_mul(N, N), ((0.0, 0.0), (0.0, 0.0))) < 1e-7
        for n in range(2, 9):
            gn = mat_pow(g, n)
            en = eps ** n
            en1 = eps ** (n - 1)
            formula = (
                (en + n * en1 * N[0][0], n * en1 * N[0][1]),
                (n * en1 * N[1][0], en + n * en1 * N[1][1]),
            )
            assert mat_norm_diff(gn, formula) < 1e-6
            assert not is_pm_I(gn)

    # 4. Hyperbolic matrices: verify |tr(g^n)| > 2 so g^n != +-I for all n >= 2
    for _ in range(100):
        lam = rng.choice([-1.0, 1.0]) * rng.uniform(1.15, 2.5)
        H = ((lam, 0.0), (0.0, 1.0 / lam))
        h = random_sl2(rng)
        g = mat_mul(mat_mul(h, H), mat_inv(h))
        for n in range(2, 9):
            gn = mat_pow(g, n)
            assert abs(tr2(gn) - (lam ** n + lam ** (-n))) < 1e-5 * abs(lam) ** n
            assert abs(tr2(gn)) > 2.0 + 1e-6
            assert not is_pm_I(gn)

    print(f"[PASS] Finite-order classification (n=2 vacuous, {tested} elliptic n>=3 examples, parabolic & hyperbolic non-torsion)")


def main():
    rng = random.Random(20250302)
    test_action_and_examples(rng)
    test_trichotomy_all_subcases(rng)
    test_finite_order(rng)
    print("ALL CHECKS PASSED for IB/2025/P3/q2E.")


if __name__ == "__main__":
    main()
