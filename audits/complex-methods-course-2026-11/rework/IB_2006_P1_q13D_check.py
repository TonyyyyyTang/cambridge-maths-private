#!/usr/bin/env python3
"""Independent verification script for IB/2006/P1/q13D.

Verifies:
1. Real integral I(a) = int_{-inf}^{inf} e^{ax} / (1 + e^x) dx = pi / sin(pi*a) for 0 < a < 1.
2. Residue of f(z) = e^{az} / (1 + e^z) at z = i*pi equals -e^{i*pi*a}.
3. Rectangular contour integral around [-R1, R2] x [0, 2*pi] satisfies:
   - C1 + C2 + C3 + C4 = -2*pi*i * e^{i*pi*a}
   - C3 = -e^{2*pi*i*a} * C1
   - |C2| <= 2*pi*e^{-(1-a)*R2} / (1 - e^{-R2}) -> 0 for a < 1
   - |C4| <= 2*pi*e^{-a*R1} / (1 - e^{-R1}) -> 0 for a > 0
4. Complex a with 0 < Re(a) < 1 also satisfies I(a) = pi / sin(pi*a).
5. Divergence for a <= 0 and a >= 1 (partial integrals grow without bound).
"""

import cmath
import math


def simpson_complex(func, a, b, n):
    """Composite Simpson's rule for complex-valued function on [a, b] (n even)."""
    assert n % 2 == 0 and n > 0
    h = (b - a) / n
    total = func(a) + func(b)
    for k in range(1, n):
        x = a + k * h
        total += (4.0 if k % 2 == 1 else 2.0) * func(x)
    return total * (h / 3.0)


def f(z, a):
    return cmath.exp(a * z) / (1.0 + cmath.exp(z))


def check_real_integrals():
    test_as = [0.1, 0.25, 1.0 / 3.0, 0.5, 0.75, 0.9]
    max_err = 0.0
    for a in test_as:
        # Choose truncation bounds so tails e^{-a*L1}/a and e^{-(1-a)*L2}/(1-a) < 1e-13
        L1 = math.ceil(35.0 / a)
        L2 = math.ceil(35.0 / (1.0 - a))
        # Use fine grid near 0 and coarser grid on tails via split intervals
        # Split into [-L1, -20], [-20, 20], [20, L2] (if needed)
        pts = sorted(set([-L1, -20.0, 0.0, 20.0, L2]))
        pts = [p for p in pts if -L1 <= p <= L2]
        val = 0.0
        for u, v in zip(pts[:-1], pts[1:]):
            n = max(400, int(40 * (v - u)))
            if n % 2 == 1:
                n += 1
            val += simpson_complex(lambda x: f(x, a).real, u, v, n).real
        exact = math.pi / math.sin(math.pi * a)
        err = abs(val - exact)
        max_err = max(max_err, err)
        assert err < 1e-10, f"Mismatch for a={a}: num={val}, exact={exact}, err={err}"
    print(f"[PASS] Real integral matches pi/sin(pi*a) for {len(test_as)} values (max err = {max_err:.3e})")


def check_residue_and_contour():
    test_as = [0.2, 0.5, 0.73]
    for a in test_as:
        # 1. Residue at z = i*pi via small circle r = 0.1
        r = 0.1
        z0 = 1j * math.pi
        res_num = simpson_complex(
            lambda t: f(z0 + r * cmath.exp(1j * t), a) * (1j * r * cmath.exp(1j * t)),
            0.0,
            2.0 * math.pi,
            400,
        ) / (2.0 * math.pi * 1j)
        res_exact = -cmath.exp(1j * math.pi * a)
        assert abs(res_num - res_exact) < 1e-12, f"Residue mismatch for a={a}"

        # 2. Finite rectangular contour with asymmetric R1, R2
        R1, R2 = 5.0, 7.0
        C1 = simpson_complex(lambda x: f(x, a), -R1, R2, 800)
        C2 = simpson_complex(lambda y: f(R2 + 1j * y, a) * 1j, 0.0, 2.0 * math.pi, 400)
        C3 = simpson_complex(lambda x: -f(x + 2j * math.pi, a), -R1, R2, 800)
        C4 = simpson_complex(lambda y: -f(-R1 + 1j * y, a) * 1j, 0.0, 2.0 * math.pi, 400)

        # Check relation C3 = -e^{2*pi*i*a} * C1
        assert abs(C3 - (-cmath.exp(2j * math.pi * a) * C1)) < 1e-12

        # Check Residue Theorem on Gamma_{R1, R2}
        total = C1 + C2 + C3 + C4
        expected_total = 2.0 * math.pi * 1j * res_exact
        assert abs(total - expected_total) < 1e-11, f"Contour sum mismatch: {total} vs {expected_total}"

        # Check ML bounds on C2 and C4
        ml_C2 = 2.0 * math.pi * math.exp(-(1.0 - a) * R2) / (1.0 - math.exp(-R2))
        ml_C4 = 2.0 * math.pi * math.exp(-a * R1) / (1.0 - math.exp(-R1))
        assert abs(C2) <= ml_C2 + 1e-12
        assert abs(C4) <= ml_C4 + 1e-12

        # Check decay of C2 and C4 at larger R
        R_big = 25.0
        C2_big = simpson_complex(lambda y: f(R_big + 1j * y, a) * 1j, 0.0, 2.0 * math.pi, 400)
        C4_big = simpson_complex(lambda y: -f(-R_big + 1j * y, a) * 1j, 0.0, 2.0 * math.pi, 400)
        assert abs(C2_big) < abs(C2) and abs(C4_big) < abs(C4)
    print("[PASS] Residue at i*pi, rectangular contour sum, C3/C1 ratio, and ML bounds verified")


def check_complex_a():
    a = 0.4 + 0.3j
    L = 80.0
    val = (
        simpson_complex(lambda x: f(x, a), -L, -15.0, 1200)
        + simpson_complex(lambda x: f(x, a), -15.0, 15.0, 1200)
        + simpson_complex(lambda x: f(x, a), 15.0, L, 1200)
    )
    exact = math.pi / cmath.sin(math.pi * a)
    err = abs(val - exact)
    assert err < 1e-10, f"Complex a mismatch: {val} vs {exact}"
    print(f"[PASS] Complex parameter a={a} matches pi/sin(pi*a) (err = {err:.3e})")


def check_divergence_outside_interval():
    # For a <= 0, integral on [-R, 0] >= R/2 -> inf
    for a in [-0.2, 0.0]:
        vals = [simpson_complex(lambda x: f(x, a).real, -R, 0.0, 400).real for R in (5.0, 10.0, 20.0)]
        assert vals[0] < vals[1] < vals[2]
        assert vals[2] >= 20.0 / 2.0 - 1e-9
    # For a >= 1, integral on [0, R] >= R/2 -> inf
    for a in [1.0, 1.2]:
        vals = [simpson_complex(lambda x: f(x, a).real, 0.0, R, 400).real for R in (5.0, 10.0, 20.0)]
        assert vals[0] < vals[1] < vals[2]
        assert vals[2] >= 20.0 / 2.0 - 1e-9
    print("[PASS] Divergence verified for a <= 0 (at -inf) and a >= 1 (at +inf)")


if __name__ == "__main__":
    check_real_integrals()
    check_residue_and_contour()
    check_complex_a()
    check_divergence_outside_interval()
    print("ALL CHECKS PASSED for IB/2006/P1/q13D")
