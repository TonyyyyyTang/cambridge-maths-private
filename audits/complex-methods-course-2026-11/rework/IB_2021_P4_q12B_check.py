"""Independent verification for IB/2021/P4/q12B (Complex Methods)."""

import cmath
import math


def gl5_integral(func, a, b, panels=400):
    """Composite 5-point Gauss-Legendre quadrature on [a, b]."""
    s1 = math.sqrt(5.0 - 2.0 * math.sqrt(10.0 / 7.0)) / 3.0
    s2 = math.sqrt(5.0 + 2.0 * math.sqrt(10.0 / 7.0)) / 3.0
    w0 = 128.0 / 225.0
    w1 = (322.0 + 13.0 * math.sqrt(70.0)) / 900.0
    w2 = (322.0 - 13.0 * math.sqrt(70.0)) / 900.0
    nodes = (-s2, -s1, 0.0, s1, s2)
    weights = (w2, w1, w0, w1, w2)
    h = (b - a) / panels
    total = 0j
    for i in range(panels):
        mid = a + (i + 0.5) * h
        half = 0.5 * h
        for x, w in zip(nodes, weights):
            total += w * func(mid + half * x)
    return total * (0.5 * h)


def contour_residue(func, z0, radius=1e-2, n=256):
    """Numerical Cauchy integral (1/(2*pi*i)) oint_{|z-z0|=radius} func(z) dz."""
    total = 0j
    for k in range(n):
        theta = 2.0 * math.pi * k / n
        z = z0 + radius * cmath.exp(1j * theta)
        dz = 1j * radius * cmath.exp(1j * theta) * (2.0 * math.pi / n)
        total += func(z) * dz
    return total / (2j * math.pi)


def N3_distinct(t, l1, l2, l3, N, n):
    """Closed-form N_3(t) for distinct lambda_3 > lambda_2 > lambda_1 > 0."""
    term1 = math.exp(-l1 * t) / ((l2 - l1) * (l3 - l1))
    term2 = -math.exp(-l2 * t) / ((l2 - l1) * (l3 - l2))
    term3 = math.exp(-l3 * t) / ((l3 - l1) * (l3 - l2))
    return n * math.exp(-l3 * t) + l1 * l2 * N * (term1 + term2 + term3)


def N3_degenerate(t, lam, l3, N, n):
    """Closed-form N_3(t) for lambda_1 = lambda_2 = lam > 0, lambda_3 > lam."""
    d = l3 - lam
    bracket = math.exp(-l3 * t) - math.exp(-lam * t) + d * t * math.exp(-lam * t)
    return n * math.exp(-l3 * t) + (lam * lam * N / (d * d)) * bracket


def rk4_system(t_end, l1, l2, l3, N, n, steps=4000):
    """4th-order Runge-Kutta integration of the 3-species decay system."""
    h = t_end / steps
    y1, y2, y3 = float(N), 0.0, float(n)

    def rhs(a, b, c):
        return (-l1 * a, l1 * a - l2 * b, l2 * b - l3 * c)

    for _ in range(steps):
        k1 = rhs(y1, y2, y3)
        k2 = rhs(y1 + 0.5 * h * k1[0], y2 + 0.5 * h * k1[1], y3 + 0.5 * h * k1[2])
        k3 = rhs(y1 + 0.5 * h * k2[0], y2 + 0.5 * h * k2[1], y3 + 0.5 * h * k2[2])
        k4 = rhs(y1 + h * k3[0], y2 + h * k3[1], y3 + h * k3[2])
        y1 += (h / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        y2 += (h / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        y3 += (h / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
    return y1, y2, y3


def test_laplace_derivative_property():
    """Verify L{f'}(s) = s L{f}(s) - f(0) numerically for complex s."""
    f = lambda t: (1.5 + 0.7 * t * t) * math.exp(-0.8 * t) * math.cos(1.3 * t)
    df = lambda t: (
        (1.4 * t - 0.8 * (1.5 + 0.7 * t * t)) * math.cos(1.3 * t)
        - 1.3 * (1.5 + 0.7 * t * t) * math.sin(1.3 * t)
    ) * math.exp(-0.8 * t)

    for s in [1.2 + 0.0j, 1.5 + 2.3j, 2.0 - 1.7j]:
        # Truncate at T=25 where exp(-(Re(s)+0.8)*25) < 1e-21
        Lf = gl5_integral(lambda t: f(t) * cmath.exp(-s * t), 0.0, 25.0, panels=300)
        Ldf = gl5_integral(lambda t: df(t) * cmath.exp(-s * t), 0.0, 25.0, panels=300)
        err = abs(Ldf - (s * Lf - f(0.0)))
        assert err < 1e-13, f"Derivative identity failed for s={s}: err={err}"
    print("PASS: Laplace derivative identity L{f'}(s) = s L{f}(s) - f(0)")


def test_distinct_case():
    """Verify N_3(t) for distinct lambda_3 > lambda_2 > lambda_1 > 0."""
    cases = [
        (0.5, 1.2, 2.7, 10.0, 3.0),
        (0.3, 0.9, 1.1, 7.5, 0.0),
        (1.0, 2.0, 5.0, 4.0, 6.0),
    ]
    for l1, l2, l3, N, n in cases:
        # Check initial value
        assert abs(N3_distinct(0.0, l1, l2, l3, N, n) - n) < 1e-14

        # Check against RK4 integration of ODE system
        for t in [0.1, 0.7, 1.8, 3.5]:
            _, _, y3_rk4 = rk4_system(t, l1, l2, l3, N, n, steps=4000)
            y3_exact = N3_distinct(t, l1, l2, l3, N, n)
            err = abs(y3_rk4 - y3_exact)
            assert err < 1e-10, f"RK4 mismatch at t={t}: err={err}"

        # Check numerical forward Laplace transform matches N3_hat(s)
        N3_hat = lambda s: n / (s + l3) + (l1 * l2 * N) / ((s + l1) * (s + l2) * (s + l3))
        for s in [1.0 + 0.0j, 1.3 + 2.1j, 2.5 - 1.4j]:
            L_num = gl5_integral(
                lambda t: N3_distinct(t, l1, l2, l3, N, n) * cmath.exp(-s * t),
                0.0,
                35.0,
                panels=400,
            )
            err = abs(L_num - N3_hat(s))
            assert err < 1e-13, f"Forward Laplace mismatch: err={err}"

        # Check Bromwich residue sum at s = -l1, -l2, -l3
        r = 0.2 * min(l2 - l1, l3 - l2)
        for t in [0.4, 2.0]:
            integrand = lambda s: N3_hat(s) * cmath.exp(s * t)
            res_sum = (
                contour_residue(integrand, -l1, radius=r)
                + contour_residue(integrand, -l2, radius=r)
                + contour_residue(integrand, -l3, radius=r)
            )
            err = abs(res_sum - N3_distinct(t, l1, l2, l3, N, n))
            assert err < 1e-11, f"Residue sum mismatch: err={err}"

    print("PASS: Distinct decay-rate solution matches ODE, Laplace transform, and Bromwich residues")


def test_degenerate_limit():
    """Verify the limit lambda_2 -> lambda_1 = lam with lambda_3 > lam."""
    cases = [
        (0.7, 2.3, 10.0, 3.0),
        (1.2, 1.5, 5.0, 1.5),
        (0.4, 3.1, 8.0, 0.0),
    ]
    for lam, l3, N, n in cases:
        assert abs(N3_degenerate(0.0, lam, l3, N, n) - n) < 1e-14

        for t in [0.2, 1.0, 2.5, 4.0]:
            # Check RK4 of degenerate ODE system
            _, _, y3_rk4 = rk4_system(t, lam, lam, l3, N, n, steps=4000)
            y3_deg = N3_degenerate(t, lam, l3, N, n)
            assert abs(y3_rk4 - y3_deg) < 1e-10

            # Check convergence of distinct formula as eps -> 0 (O(eps) convergence)
            eps1, eps2 = 1e-4, 1e-5
            err1 = abs(N3_distinct(t, lam, lam + eps1, l3, N, n) - y3_deg)
            err2 = abs(N3_distinct(t, lam, lam + eps2, l3, N, n) - y3_deg)
            assert err2 < 1e-3 and err2 < 0.2 * err1, f"Limit failed: err1={err1}, err2={err2}"

            # Check non-negativity when N >= 0, n >= 0
            assert y3_deg >= -1e-15

        # Check Bromwich residue sum at double pole s = -lam and simple pole s = -l3
        N3_hat_deg = lambda s: n / (s + l3) + (lam * lam * N) / ((s + lam) ** 2 * (s + l3))
        r = 0.25 * (l3 - lam)
        for t in [0.5, 2.2]:
            integrand = lambda s: N3_hat_deg(s) * cmath.exp(s * t)
            res_sum = (
                contour_residue(integrand, -lam, radius=r)
                + contour_residue(integrand, -l3, radius=r)
            )
            err = abs(res_sum - N3_degenerate(t, lam, l3, N, n))
            assert err < 1e-11, f"Degenerate residue mismatch: err={err}"

    print("PASS: Degenerate limit lambda_2 -> lambda_1 matches ODE, limit convergence, and double-pole residue")


if __name__ == "__main__":
    test_laplace_derivative_property()
    test_distinct_case()
    test_degenerate_limit()
    print("ALL CHECKS PASSED")
