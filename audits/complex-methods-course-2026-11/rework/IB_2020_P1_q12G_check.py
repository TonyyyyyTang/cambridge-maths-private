#!/usr/bin/env python3
r"""Independent verification for IB/2020/P1/q12G.

Verifies:
1. Branches sigma_1 on D_1 = C \ (-inf, 0] and sigma_2 on D_2 = C \ [0, inf),
   including sigma_2(z) = i*sigma_1(-z) and sign relations on H_+ and H_-.
2. Glued analytic branch varphi(z) of sqrt(1 - z^2) on C \ [-1, 1]:
   overlap agreement on C \ R, varphi(z)^2 = 1 - z^2, varphi(2i) = sqrt(5),
   smooth analytic continuation (Cauchy-Riemann) across (-inf, -1) and (1, inf),
   and equivalence with -i*z*sigma_1(1 - 1/z^2).
3. Identity varphi(1/z) = -i*sigma_1(1 - z^2)/z for 0 < |z| < 1.
4. Laurent coefficients of varphi(1/z) about 0 via Cauchy contour integrals:
   a_{-1} = -i, a_0 = 0, a_1 = i/2, a_2 = 0, a_3 = i/8, a_4 = 0, a_5 = i/16.
5. Residue of g(z) = f(1/z)/z^2 at 0 equals -i.
6. Direct numerical contour integrals int_{|z|=2} f(z) dz and int_{|w|=1/2} g(w) dw
   both equal +2*pi, cross-checked against dogbone integral + residues at +/- i.
"""

import cmath
import math


def simpson(func, a: float, b: float, n: int) -> complex:
    assert n % 2 == 0 and n > 0
    h = (b - a) / n
    total = func(a) + func(b)
    for k in range(1, n):
        total += (4 if k % 2 == 1 else 2) * func(a + k * h)
    return total * h / 3.0


def sigma1(z: complex) -> complex:
    r"""Principal branch of z^{1/2} on D_1 = C \ (-inf, 0]."""
    assert not (z.imag == 0.0 and z.real <= 0.0), f"z={z} on branch cut of sigma1"
    r = abs(z)
    theta = math.atan2(z.imag, z.real)  # in (-pi, pi) for z in D_1
    return math.sqrt(r) * cmath.exp(0.5j * theta)


def sigma2(z: complex) -> complex:
    r"""Branch of z^{1/2} on D_2 = C \ [0, inf) with arg in (0, 2*pi)."""
    assert not (z.imag == 0.0 and z.real >= 0.0), f"z={z} on branch cut of sigma2"
    r = abs(z)
    theta = math.atan2(z.imag, z.real)
    if theta < 0.0:
        theta += 2.0 * math.pi  # now in (0, 2*pi)
    return math.sqrt(r) * cmath.exp(0.5j * theta)


def phi_omega1(z: complex) -> complex:
    return -1j * sigma1(z - 1.0) * sigma1(z + 1.0)


def phi_omega2(z: complex) -> complex:
    return -1j * sigma2(z - 1.0) * sigma2(z + 1.0)


def phi(z: complex) -> complex:
    r"""Analytic branch of sqrt(1 - z^2) on C \ [-1, 1] with phi(2i) = sqrt(5)."""
    assert not (z.imag == 0.0 and -1.0 <= z.real <= 1.0), f"z={z} on cut [-1, 1]"
    if z.imag != 0.0 or z.real > 1.0:
        return phi_omega1(z)
    return phi_omega2(z)


def test_sigma1_sigma2() -> None:
    pts_upper = [complex(x, y) for x in [-2.0, 0.0, 1.5] for y in [0.2, 1.5]]
    pts_lower = [complex(x, -y) for x in [-2.0, 0.0, 1.5] for y in [0.2, 1.5]]

    for z in pts_upper + pts_lower:
        s1 = sigma1(z)
        s2 = sigma2(z)
        assert abs(s1 * s1 - z) < 1e-14
        assert abs(s2 * s2 - z) < 1e-14
        assert s1.real > 0.0
        assert s2.imag > 0.0
        assert abs(s2 - 1j * sigma1(-z)) < 1e-14

    for z in pts_upper:
        assert abs(sigma2(z) - sigma1(z)) < 1e-14
    for z in pts_lower:
        assert abs(sigma2(z) + sigma1(z)) < 1e-14

    print("[PASS] sigma_1 and sigma_2 satisfy squaring, half-plane signs, sigma_2(z)=i*sigma_1(-z), and H+/H- relations")


def test_phi_construction() -> None:
    # 1. Exact value at 2i
    assert abs(phi(2j) - math.sqrt(5.0)) < 1e-15

    # 2. Overlap agreement on C \ R
    max_overlap_err = 0.0
    for x in [-3.0, -1.0, -0.3, 0.0, 0.7, 1.0, 2.5]:
        for y in [-2.0, -0.3, 0.3, 2.0]:
            z = complex(x, y)
            p1 = phi_omega1(z)
            p2 = phi_omega2(z)
            max_overlap_err = max(max_overlap_err, abs(p1 - p2))
            assert abs(p1 - p2) < 1e-14

    # 3. Squaring, equivalence with -i*z*sigma1(1 - 1/z^2), and analyticity across (-inf,-1) and (1,inf)
    test_pts = [
        -3.5 + 0j, -1.5 + 0j, 1.5 + 0j, 3.5 + 0j,
        2j, -2j, 0.5j, -0.5j, 1.2 + 0.8j, -1.3 - 0.7j,
    ]
    h = 1e-6
    max_cr_err = 0.0
    max_alt_err = 0.0
    for z in test_pts:
        pz = phi(z)
        assert abs(pz * pz - (1.0 - z * z)) < 1e-13
        alt = -1j * z * sigma1(1.0 - 1.0 / (z * z))
        max_alt_err = max(max_alt_err, abs(pz - alt))
        assert abs(pz - alt) < 1e-13

        # Cauchy-Riemann check (especially across real rays (-inf,-1) and (1,inf))
        d_dx = (phi(z + h) - phi(z - h)) / (2 * h)
        d_dy = (phi(z + 1j * h) - phi(z - 1j * h)) / (2 * h)
        cr = max(abs(d_dx.real - d_dy.imag), abs(d_dx.imag + d_dy.real))
        max_cr_err = max(max_cr_err, cr)
        assert cr < 1e-8

    print(
        f"[PASS] phi(z) verified on C\\[-1,1]: phi(2i)=sqrt(5), overlap_err={max_overlap_err:.2e}, "
        f"alt_err={max_alt_err:.2e}, CR_err_across_real_rays={max_cr_err:.2e}"
    )


def test_identity_and_laurent() -> None:
    # 1. Identity phi(1/z) = -i*sigma1(1 - z^2)/z on 0 < |z| < 1
    max_id_err = 0.0
    for r in [0.1, 0.4, 0.75, 0.92]:
        for k in range(16):
            z = r * cmath.exp(2j * math.pi * k / 16.0)
            lhs = phi(1.0 / z)
            rhs = -1j * sigma1(1.0 - z * z) / z
            err = abs(lhs - rhs)
            max_id_err = max(max_id_err, err)
            assert err < 1e-13

    # 2. Laurent coefficients via Cauchy integral on |z| = 0.5
    r = 0.5
    expected = {
        -2: 0j,
        -1: -1j,
        0: 0j,
        1: 0.5j,
        2: 0j,
        3: 0.125j,
        4: 0j,
        5: 0.0625j,
    }
    max_laurent_err = 0.0
    for n, exp_val in expected.items():
        def integrand(theta: float, n=n) -> complex:
            z = r * cmath.exp(1j * theta)
            dz = 1j * z
            return (phi(1.0 / z) / (z ** (n + 1))) * dz

        coeff = simpson(integrand, 0.0, 2.0 * math.pi, 1000) / (2j * math.pi)
        err = abs(coeff - exp_val)
        max_laurent_err = max(max_laurent_err, err)
        assert err < 1e-12, f"Laurent coeff a_{n} mismatch: got {coeff}, expected {exp_val}"

    print(
        f"[PASS] phi(1/z) = -i*sigma1(1-z^2)/z (max_err={max_id_err:.2e}) and "
        f"Laurent coeffs a_-1=-i, a_1=i/2, a_3=i/8 verified (max_err={max_laurent_err:.2e})"
    )


def test_residue_and_contour_integral() -> None:
    f = lambda z: phi(z) / (1.0 + z * z)
    g = lambda w: f(1.0 / w) / (w * w)

    # 1. Check g(w) = -i*sigma1(1 - w^2) / (w*(1 + w^2)) on 0 < |w| < 1
    for w in [0.3, -0.4, 0.2 + 0.3j, -0.3 - 0.2j]:
        assert abs(g(w) - (-1j * sigma1(1.0 - w * w) / (w * (1.0 + w * w)))) < 1e-14

    # 2. Residue of g at 0 via Cauchy integral on |w| = 0.4
    r_g = 0.4
    res_g = simpson(
        lambda th: g(r_g * cmath.exp(1j * th)) * (1j * r_g * cmath.exp(1j * th)),
        0.0,
        2.0 * math.pi,
        1000,
    ) / (2j * math.pi)
    assert abs(res_g - (-1j)) < 1e-13

    # 3. Direct contour integral int_{|z|=2} f(z) dz (positively oriented)
    R = 2.0
    int_f = simpson(
        lambda th: f(R * cmath.exp(1j * th)) * (1j * R * cmath.exp(1j * th)),
        0.0,
        2.0 * math.pi,
        2000,
    )
    # Also int_{|w|=1/2} g(w) dw (positively oriented)
    r_half = 0.5
    int_g = simpson(
        lambda th: g(r_half * cmath.exp(1j * th)) * (1j * r_half * cmath.exp(1j * th)),
        0.0,
        2.0 * math.pi,
        2000,
    )
    assert abs(int_f - 2.0 * math.pi) < 1e-12, f"int f = {int_f}, expected 2*pi"
    assert abs(int_g - 2.0 * math.pi) < 1e-12, f"int g = {int_g}, expected 2*pi"
    assert abs(int_f - int_g) < 1e-12

    # 4. Independent cross-check: dogbone integral around [-1, 1] + 2*pi*i*(Res_{i} f + Res_{-i} f)
    # Substitute x = sin(t), t in [-pi/2, pi/2], for smooth quadrature of int_{-1}^1 sqrt(1-x^2)/(1+x^2) dx
    real_cut_int = simpson(
        lambda t: (math.cos(t) ** 2) / (1.0 + math.sin(t) ** 2),
        -0.5 * math.pi,
        0.5 * math.pi,
        1000,
    ).real
    dogbone = -2.0 * real_cut_int
    # Residues of f at +i and -i
    res_plus_i = phi(1j) / 2j
    res_minus_i = phi(-1j) / (-2j)
    cross_check = dogbone + 2j * math.pi * (res_plus_i + res_minus_i)
    assert abs(cross_check - 2.0 * math.pi) < 1e-12

    print(
        f"[PASS] Res_{{w=0}} g = {res_g.imag:.12f}i (-i); "
        f"int_{{|z|=2}} f(z) dz = {int_f.real:.12f} (err={abs(int_f - 2*math.pi):.2e}); "
        f"int_{{|w|=1/2}} g(w) dw = {int_g.real:.12f}; "
        f"dogbone+poles cross-check = {cross_check.real:.12f}"
    )


if __name__ == "__main__":
    test_sigma1_sigma2()
    test_phi_construction()
    test_identity_and_laurent()
    test_residue_and_contour_integral()
    print("ALL CHECKS PASSED FOR IB/2020/P1/q12G")
