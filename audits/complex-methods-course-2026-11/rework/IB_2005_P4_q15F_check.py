#!/usr/bin/env python3
"""Independent verification script for IB/2005/P4/q15F (Complex Methods).

Standard library only (math, cmath).
Verifies:
1. Fourier coefficients a_n, b_n and complex coefficients c_n for integer lambda
   (negative, zero, positive) and non-integer real lambda via composite Simpson quadrature.
2. Pointwise convergence of the Fourier series on (-pi, pi) and midpoint jump at x = +-pi.
3. Parseval's identity for general non-integer lambda and specifically lambda = 1/2.
4. Direct partial-sum (with Euler-Maclaurin / tail bound) verification of
   sum_{n=1}^inf n^2 / (4n^2 - 1)^2 = pi^2 / 64.
"""

import cmath
import math


def simpson(func, a, b, n_intervals=10000):
    """Composite Simpson's rule on [a, b] with even n_intervals."""
    assert n_intervals % 2 == 0
    h = (b - a) / n_intervals
    total = func(a) + func(b)
    for k in range(1, n_intervals):
        x = a + k * h
        total += (4 if k % 2 == 1 else 2) * func(x)
    return total * h / 3.0


def b_n_formula(lam, n):
    """Closed-form Fourier sine coefficient b_n for f(x) = sin(lam * x)."""
    if isinstance(lam, int) or lam == int(lam):
        m = int(lam)
        if m == 0:
            return 0.0
        if n == abs(m):
            return 1.0 if m > 0 else -1.0
        return 0.0
    return 2.0 * ((-1) ** (n - 1)) * n * math.sin(lam * math.pi) / (math.pi * (n * n - lam * lam))


def c_n_formula(lam, n):
    """Closed-form complex Fourier coefficient c_n for f(x) = sin(lam * x)."""
    if isinstance(lam, int) or lam == int(lam):
        m = int(lam)
        val = 0.0
        if n == m:
            val += 1.0
        if n == -m:
            val -= 1.0
        return val / (2.0j)
    if n == 0:
        return 0.0j
    return 1.0j * ((-1) ** n) * n * math.sin(lam * math.pi) / (math.pi * (n * n - lam * lam))


def test_integer_lambda():
    for lam in [-3, -1, 0, 1, 2, 5]:
        f = lambda x, L=lam: math.sin(L * x)
        for n in range(0, 8):
            a_num = simpson(lambda x, n=n: f(x) * math.cos(n * x), -math.pi, math.pi) / math.pi
            assert abs(a_num) < 1e-12, f"a_{n} nonzero for lam={lam}: {a_num}"
        for n in range(1, 8):
            b_num = simpson(lambda x, n=n: f(x) * math.sin(n * x), -math.pi, math.pi) / math.pi
            b_exp = b_n_formula(lam, n)
            assert abs(b_num - b_exp) < 1e-12, f"lam={lam}, n={n}: {b_num} vs {b_exp}"
        for n in range(-6, 7):
            c_num = simpson(lambda x, n=n: f(x) * cmath.exp(-1j * n * x), -math.pi, math.pi) / (2.0 * math.pi)
            c_exp = c_n_formula(lam, n)
            assert abs(c_num - c_exp) < 1e-12, f"c_{n} mismatch for lam={lam}: {c_num} vs {c_exp}"
    print("[PASS] Integer lambda (negative, zero, positive): a_n, b_n, c_n match to < 1e-12.")


def test_non_integer_lambda():
    for lam in [-2.3, -0.5, 0.5, 1.25, math.pi / 2.0]:
        f = lambda x, L=lam: math.sin(L * x)
        for n in range(0, 10):
            a_num = simpson(lambda x, n=n: f(x) * math.cos(n * x), -math.pi, math.pi) / math.pi
            assert abs(a_num) < 1e-11, f"a_{n} nonzero for lam={lam}: {a_num}"
        for n in range(1, 10):
            b_num = simpson(lambda x, n=n: f(x) * math.sin(n * x), -math.pi, math.pi) / math.pi
            b_exp = b_n_formula(lam, n)
            assert abs(b_num - b_exp) < 1e-11, f"lam={lam}, n={n}: {b_num} vs {b_exp}"
        for n in range(-6, 7):
            c_num = simpson(lambda x, n=n: f(x) * cmath.exp(-1j * n * x), -math.pi, math.pi) / (2.0 * math.pi)
            c_exp = c_n_formula(lam, n)
            assert abs(c_num - c_exp) < 1e-11, f"c_{n} mismatch for lam={lam}: {c_num} vs {c_exp}"
    print("[PASS] Non-integer real lambda: a_n, b_n, c_n match quadrature to < 1e-11.")


def test_pointwise_convergence():
    lam = 0.5
    N = 20000
    for x in [-2.5, -1.0, 0.0, 0.7, 2.0]:
        s = sum(b_n_formula(lam, n) * math.sin(n * x) for n in range(1, N + 1))
        err = abs(s - math.sin(lam * x))
        assert err < 5e-4, f"Pointwise error too large at x={x}: {err}"
    # At endpoints x = +-pi, every term vanishes so series sums to 0 (average of jump +-sin(lam*pi))
    for x_end in [-math.pi, math.pi]:
        s_end = sum(b_n_formula(lam, n) * math.sin(n * x_end) for n in range(1, 100))
        assert abs(s_end) < 1e-12
    print("[PASS] Pointwise convergence on (-pi, pi) and midpoint jump value 0 at x = +-pi verified.")


def test_parseval_and_sum():
    # General non-integer lambda Parseval check
    for lam in [0.5, 0.3, 1.7, -0.8]:
        lhs = simpson(lambda x, L=lam: math.sin(L * x) ** 2, -math.pi, math.pi) / math.pi
        lhs_closed = 1.0 - math.sin(2.0 * lam * math.pi) / (2.0 * lam * math.pi)
        assert abs(lhs - lhs_closed) < 1e-12
        N = 100000
        # Asymptotic tail: b_n^2 ~ 4 sin^2(lam*pi) / (pi^2 n^2), tail sum_{N+1}^inf 1/n^2 ~ 1/(N+0.5)
        rhs_partial = sum(b_n_formula(lam, n) ** 2 for n in range(1, N + 1))
        tail_approx = (4.0 * math.sin(lam * math.pi) ** 2 / (math.pi ** 2)) / (N + 0.5)
        assert abs((rhs_partial + tail_approx) - lhs_closed) < 1e-10, (
            f"Parseval mismatch for lam={lam}: {rhs_partial + tail_approx} vs {lhs_closed}"
        )

    # Specific sum for lambda = 1/2: sum_{n=1}^inf n^2 / (4n^2 - 1)^2 = pi^2 / 64
    target = (math.pi ** 2) / 64.0
    N = 100000
    partial = sum((n * n) / ((4 * n * n - 1) ** 2) for n in range(1, N + 1))
    # Tail: n^2/(4n^2-1)^2 = 1/(16 n^2) + 1/(32 n^4) + ...
    # sum_{n=N+1}^inf 1/n^2 = 1/(N + 1/2) - 1/(12 N^3) + O(N^-5)
    tail_est = (1.0 / 16.0) * (1.0 / (N + 0.5))
    err = abs((partial + tail_est) - target)
    assert err < 1e-12, f"Sum mismatch: partial+tail={partial + tail_est}, target={target}, err={err}"

    # Verify independent partial-fraction identity for every n
    for n in range(1, 50):
        lhs_term = (n * n) / ((4 * n * n - 1) ** 2)
        rhs_term = (1.0 / 16.0) * (
            1.0 / ((2 * n - 1) ** 2)
            + 1.0 / (2 * n - 1)
            - 1.0 / (2 * n + 1)
            + 1.0 / ((2 * n + 1) ** 2)
        )
        assert abs(lhs_term - rhs_term) < 1e-15

    print(f"[PASS] Parseval identity verified; sum = {partial + tail_est:.15f}, pi^2/64 = {target:.15f}, err = {err:.2e}.")


if __name__ == "__main__":
    test_integer_lambda()
    test_non_integer_lambda()
    test_pointwise_convergence()
    test_parseval_and_sum()
    print("ALL CHECKS PASSED FOR IB/2005/P4/q15F.")
