#!/usr/bin/env python3
"""Independent verification for IB/2002/P4/q17B.

Verifies:
(a) Jordan's inequality sin(theta) >= 2*theta/pi on [0, pi/2], the explicit
    Jordan bound |int_{Gamma_R} f(z) e^{i*lambda*z} dz| <= (pi/lambda)*M_R*(1 - e^{-lambda*R}),
    and convergence to 0 as R -> infinity for holomorphic and non-holomorphic continuous f.
(b) Cauchy's theorem on the indented semicircular contour C_{r,R} for e^{iz}/z,
    small-semicircle limit int_{Gamma_r} (e^{iz}/z) dz -> i*pi with error <= pi*r,
    exact finite-R identity int_0^R (sin x / x) dx = pi/2 - (1/(2i)) int_{Gamma_R} (e^{iz}/z) dz,
    and direct high-precision numerical evaluation of int_0^infinity (sin x / x) dx = pi/2.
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


def int_gamma(func, R: float, n: int = 2000) -> complex:
    """Anticlockwise integral along Gamma_R: z = R*e^{i*theta}, theta in [0, pi]."""
    def integrand(theta: float) -> complex:
        z = R * cmath.exp(1j * theta)
        dz_dtheta = 1j * z
        return func(z) * dz_dtheta
    return simpson(integrand, 0.0, math.pi, n)


def test_part_a() -> None:
    # 1. Check sin(theta) >= 2*theta/pi on [0, pi/2]
    for k in range(1001):
        theta = (math.pi / 2.0) * k / 1000.0
        assert math.sin(theta) >= 2.0 * theta / math.pi - 1e-15

    # 2. Test Jordan's bound and decay on three functions (including non-holomorphic continuous)
    test_funcs = [
        ("1/z", lambda z: 1.0 / z, lambda R: 1.0 / R),
        ("1/(z^2+1)", lambda z: 1.0 / (z * z + 1.0), lambda R: 1.0 / (R * R - 1.0)),
        ("1/sqrt(|z|)", lambda z: 1.0 / math.sqrt(abs(z)), lambda R: 1.0 / math.sqrt(R)),
    ]

    for name, f, m_bound in test_funcs:
        for lam in [0.5, 1.0, 2.5]:
            prev_bound = float("inf")
            last_abs = float("inf")
            for R in [5.0, 20.0, 80.0]:
                val = int_gamma(lambda z: f(z) * cmath.exp(1j * lam * z), R, n=4000)
                bound = (math.pi / lam) * m_bound(R) * (1.0 - math.exp(-lam * R))
                assert abs(val) <= bound + 1e-12, (
                    f"Jordan bound failed for {name}, lam={lam}, R={R}: |val|={abs(val)}, bound={bound}"
                )
                assert bound < prev_bound, f"Expected bound decay for {name}, lam={lam}, R={R}"
                prev_bound = bound
                last_abs = abs(val)
            assert last_abs <= prev_bound + 1e-12
            assert last_abs < (0.8 if name == "1/sqrt(|z|)" else 0.05)

    print("[PASS] Part (a): sin(theta) >= 2*theta/pi and Jordan's bound/decay verified for 3 test functions x 3 lambdas")


def test_part_b() -> None:
    g = lambda z: cmath.exp(1j * z) / z

    # 1. Cauchy's theorem on C_{r,R} = [r,R] + Gamma_R + [-R,-r] - Gamma_r
    max_cauchy_err = 0.0
    for r, R in [(0.2, 5.0), (0.05, 12.0), (0.5, 25.0)]:
        i_pos = simpson(lambda x: g(complex(x, 0.0)), r, R, 4000)
        i_neg = simpson(lambda x: g(complex(x, 0.0)), -R, -r, 4000)
        i_R = int_gamma(g, R, n=max(4000, 2 * int(400 * R)))
        i_r = int_gamma(g, r, n=2000)
        closed = i_pos + i_R + i_neg - i_r
        max_cauchy_err = max(max_cauchy_err, abs(closed))
        assert abs(closed) < 1e-11, f"Cauchy integral nonzero for r={r}, R={R}: {closed}"

        # Also check real-segment combination = 2i * int_r^R (sin x / x) dx
        i_sinc = simpson(lambda x: math.sin(x) / x, r, R, 4000)
        assert abs((i_pos + i_neg) - 2j * i_sinc) < 1e-12

    print(f"[PASS] Part (b.1): Cauchy's theorem on indented contour C_{{r,R}} verified (max_err={max_cauchy_err:.2e})")

    # 2. Small semicircle limit int_{Gamma_r} (e^{iz}/z) dz -> i*pi with error <= pi*r
    for r in [0.5, 0.1, 0.01, 0.001]:
        i_r = int_gamma(g, r, n=1000)
        err = abs(i_r - 1j * math.pi)
        assert err <= math.pi * r + 1e-12, f"Small arc error {err} > pi*r={math.pi*r}"
    print(f"[PASS] Part (b.2): Small semicircle integral -> i*pi with |err| <= pi*r (at r=1e-3, err={err:.3e})")

    # 3. Exact finite-R identity: int_0^R (sin x / x) dx = pi/2 - (1/(2i)) * int_{Gamma_R} (e^{iz}/z) dz
    sinc = lambda x: 1.0 if x == 0.0 else math.sin(x) / x
    max_id_err = 0.0
    for R in [1.0, 5.0, 20.0, 60.0]:
        lhs = simpson(sinc, 0.0, R, max(4000, 2 * int(200 * R))).real
        i_R = int_gamma(g, R, n=max(6000, 2 * int(400 * R)))
        rhs = math.pi / 2.0 - (i_R / 2j)
        err = abs(lhs - rhs)
        max_id_err = max(max_id_err, err)
        assert err < 1e-10, f"Finite-R identity mismatch at R={R}: lhs={lhs}, rhs={rhs}, err={err}"
    print(f"[PASS] Part (b.3): Exact finite-R identity verified for R in [1,5,20,60] (max_err={max_id_err:.2e})")

    # 4. Direct numerical evaluation of int_0^inf (sin x / x) dx using alternating arches + Euler transform
    # Compute a_k = int_{k*pi}^{(k+1)*pi} (sin x / x) dx for k = 0..59; use direct sum for k=0..19
    # and Euler transformation on the alternating tail k=20..59.
    arches = [simpson(sinc, k * math.pi, (k + 1) * math.pi, 200).real for k in range(60)]
    head = sum(arches[:20])
    tail_terms = arches[20:]  # alternating signs, decreasing magnitudes
    # Euler series acceleration: sum_{n>=0} u_n = sum_{k>=0} (Delta^k u_0) / 2^{k+1}
    # where u_n = (-1)^n b_n, so Delta^k u_0 = sum_{j=0}^k binom(k,j) u_j
    curr = list(tail_terms)
    euler_tail = 0.0
    for k in range(len(tail_terms)):
        euler_tail += curr[0] / (2.0 ** (k + 1))
        curr = [curr[j] + curr[j + 1] for j in range(len(curr) - 1)]
    approx = head + euler_tail
    err_pi2 = abs(approx - math.pi / 2.0)
    assert err_pi2 < 1e-13, f"Direct Dirichlet integral mismatch: got {approx}, pi/2={math.pi/2}, err={err_pi2}"
    print(f"[PASS] Part (b.4): Direct Dirichlet integral = {approx:.15f}, pi/2 = {math.pi/2:.15f} (err={err_pi2:.2e})")


if __name__ == "__main__":
    test_part_a()
    test_part_b()
    print("ALL CHECKS PASSED FOR IB/2002/P4/q17B")
