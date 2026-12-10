#!/usr/bin/env python3
"""Independent verification for IB/2004/P2/q16A.

Instantiates three non-trivial analytic functions on the open unit disc Omega = {|z| < 1}
(including functions with singularities on or near |z| = 1 and without elementary primitives)
and verifies numerically every step of the Cauchy-theorem proof:
1. Triangle Cauchy theorem: int_{[0,z]} + int_{[z,z+h]} + int_{[z+h,0]} f = 0.
2. Path independence of g(z) = int_{[0,z]} f(zeta) dzeta across straight, polygonal, and curved paths.
3. Exact difference identity g(z+h) - g(z) = int_{[z, z+h]} f(zeta) dzeta.
4. ML-estimate bound |(g(z+h)-g(z))/h - f(z)| <= max_{t in [0,1]} |f(z+th) - f(z)| -> 0
   along multiple complex directions h -> 0, proving g'(z) = f(z).
5. Cauchy-Riemann equations for g on Omega, plus exact check against -log(1-z) for 1/(1-z).
6. Contrast on punctured disc: f(z) = 1/z has nonzero closed-loop integral 2*pi*i.
"""

import cmath
import math


def simpson_segment(f, a: complex, b: complex, n: int = 400) -> complex:
    assert n % 2 == 0 and n > 0
    dt = 1.0 / n
    d = b - a
    total = f(a) + f(b)
    for k in range(1, n):
        z = a + (k * dt) * d
        total += (4 if k % 2 == 1 else 2) * f(z)
    return total * (dt / 3.0) * d


def simpson_curve(f, gamma, gamma_prime, n: int = 400) -> complex:
    assert n % 2 == 0 and n > 0
    dt = 1.0 / n
    total = f(gamma(0.0)) * gamma_prime(0.0) + f(gamma(1.0)) * gamma_prime(1.0)
    for k in range(1, n):
        t = k * dt
        total += (4 if k % 2 == 1 else 2) * f(gamma(t)) * gamma_prime(t)
    return total * (dt / 3.0)


def g_def(f, z: complex, n: int = 600) -> complex:
    return simpson_segment(f, 0j, z, n=n)


def test_analytic_functions() -> None:
    functions = [
        ("1/(1-z)", lambda z: 1.0 / (1.0 - z), lambda z: -cmath.log(1.0 - z)),
        ("exp(z^2)/(z-1.2i)", lambda z: cmath.exp(z * z) / (z - 1.2j), None),
        ("sin(2z)/(1+z^2)^2", lambda z: cmath.sin(2.0 * z) / ((1.0 + z * z) ** 2), None),
    ]

    test_points = [0.0 + 0j, 0.3 + 0.4j, -0.5 + 0.2j, 0.2 - 0.6j, -0.4 - 0.4j]
    directions = [1.0, 1j, cmath.exp(1j * math.pi / 3.0), cmath.exp(-2j * math.pi / 5.0)]

    for name, f, exact_g in functions:
        max_tri_err = 0.0
        max_path_err = 0.0
        max_diff_err = 0.0
        max_deriv_err = 0.0
        max_cr_err = 0.0
        max_exact_err = 0.0

        for z in test_points:
            assert abs(z) < 1.0
            gz = g_def(f, z, n=1000)

            if exact_g is not None:
                err_ex = abs(gz - exact_g(z))
                max_exact_err = max(max_exact_err, err_ex)
                assert err_ex < 1e-11, f"Exact primitive mismatch for {name} at {z}: {err_ex}"

            # Path independence: polygonal path 0 -> w -> z and curved path inside Omega
            w = 0.25 - 0.3j
            g_poly = simpson_segment(f, 0j, w, 1000) + simpson_segment(f, w, z, 1000)
            # Curved path gamma(t) = t*z + 0.15*t*(1-t)*i (stays in |gamma| < 1)
            gamma = lambda t, z=z: t * z + 0.15j * t * (1.0 - t)
            gamma_p = lambda t, z=z: z + 0.15j * (1.0 - 2.0 * t)
            g_curved = simpson_curve(f, gamma, gamma_p, 1000)
            max_path_err = max(max_path_err, abs(gz - g_poly), abs(gz - g_curved))
            assert abs(gz - g_poly) < 1e-11 and abs(gz - g_curved) < 1e-11

            # Triangle Cauchy theorem and difference identity for macroscopic h
            h_big = 0.12 * cmath.exp(0.7j)
            assert abs(z + h_big) < 1.0
            tri = (
                simpson_segment(f, 0j, z, 1000)
                + simpson_segment(f, z, z + h_big, 1000)
                + simpson_segment(f, z + h_big, 0j, 1000)
            )
            max_tri_err = max(max_tri_err, abs(tri))
            assert abs(tri) < 1e-11

            diff_lhs = g_def(f, z + h_big, n=1000) - g_def(f, z, n=1000)
            diff_rhs = simpson_segment(f, z, z + h_big, 1000)
            max_diff_err = max(max_diff_err, abs(diff_lhs - diff_rhs))
            assert abs(diff_lhs - diff_rhs) < 1e-11

            # Complex derivative g'(z) = f(z) along 4 directions + ML-bound check
            fz = f(z)
            for u in directions:
                for r in [1e-2, 1e-4, 1e-6]:
                    h = r * u
                    dq = (g_def(f, z + h, n=1000) - gz) / h
                    err = abs(dq - fz)
                    # Compute M = max_{t in [0,1]} |f(z+th) - f(z)| on sample grid
                    M = max(abs(f(z + (k / 100.0) * h) - fz) for k in range(101))
                    assert err <= M + 1e-8, f"ML bound violated for {name}: err={err}, M={M}"
                    if r == 1e-6:
                        max_deriv_err = max(max_deriv_err, err)
                        assert err < 1e-4 * (1.0 + abs(fz))

            # Cauchy-Riemann check via central differences
            step = 1e-5
            dg_dx = (g_def(f, z + step, 1000) - g_def(f, z - step, 1000)) / (2 * step)
            dg_dy = (g_def(f, z + 1j * step, 1000) - g_def(f, z - 1j * step, 1000)) / (2 * step)
            cr = max(abs(dg_dx.real - dg_dy.imag), abs(dg_dx.imag + dg_dy.real))
            max_cr_err = max(max_cr_err, cr)
            assert cr < 1e-7 * (1.0 + abs(fz))

        extra = f", exact_err={max_exact_err:.2e}" if exact_g is not None else ""
        print(
            f"[PASS] f(z)={name:18s}: tri={max_tri_err:.2e}, path={max_path_err:.2e}, "
            f"diff={max_diff_err:.2e}, |dq-f(z)|={max_deriv_err:.2e}, CR={max_cr_err:.2e}{extra}"
        )


def test_punctured_disc_counterexample() -> None:
    # f(z) = 1/z on 0 < |z| < 1 has nonzero loop integral 2*pi*i around |z|=0.5
    r = 0.5
    val = simpson_curve(
        lambda z: 1.0 / z,
        lambda t: r * cmath.exp(2j * math.pi * t),
        lambda t: 2j * math.pi * r * cmath.exp(2j * math.pi * t),
        n=400,
    )
    assert abs(val - 2j * math.pi) < 1e-13
    print(f"[PASS] Counterexample f(z)=1/z on punctured disc: loop integral = {val.imag:.12f}i (= 2*pi*i != 0)")


if __name__ == "__main__":
    test_analytic_functions()
    test_punctured_disc_counterexample()
    print("ALL CHECKS PASSED FOR IB/2004/P2/q16A")
