#!/usr/bin/env python3
"""Independent verification for IB/2019/P3/q4D."""

import cmath
import math


def w_map(z: complex) -> complex:
    return 1j * (1.0 - z) / (1.0 + z)


def phi(x: float, y: float, phi0: float = 1.0) -> float:
    """Closed-form solution phi(x, y) = (2*phi0/pi) * atan(2*y / (1 - x^2 - y^2))."""
    return (2.0 * phi0 / math.pi) * math.atan(2.0 * y / (1.0 - x * x - y * y))


def phi_from_w(z: complex, phi0: float = 1.0) -> float:
    w = w_map(z)
    arg_w = math.atan2(w.imag, w.real)  # in (0, pi) for Im(w) > 0
    assert 0.0 < arg_w < math.pi
    return phi0 * (1.0 - 2.0 * arg_w / math.pi)


def phi_fourier(r: float, theta: float, phi0: float = 1.0, terms: int = 200) -> float:
    s = 0.0
    for n in range(terms):
        k = 2 * n + 1
        s += (r**k) * math.sin(k * theta) / k
    return (4.0 * phi0 / math.pi) * s


def phi_poisson_quad(r: float, theta: float, phi0: float = 1.0, n: int = 2000) -> float:
    """Composite Simpson integration of the Poisson integral on (0, pi) and (pi, 2*pi)."""
    assert n % 2 == 0

    def kernel(alpha: float) -> float:
        return (1.0 - r * r) / (1.0 - 2.0 * r * math.cos(theta - alpha) + r * r)

    def simpson(a: float, b: float) -> float:
        h = (b - a) / n
        total = kernel(a) + kernel(b)
        for j in range(1, n):
            alpha = a + j * h
            total += (4.0 if j % 2 == 1 else 2.0) * kernel(alpha)
        return (h / 3.0) * total

    upper = simpson(0.0, math.pi)
    lower = simpson(math.pi, 2.0 * math.pi)
    return phi0 * (upper - lower) / (2.0 * math.pi)


def main() -> None:
    phi0 = 2.75

    # 1. Verify Mobius map formula and image of D and dD
    max_map_err = 0.0
    test_pts = [
        (0.0, 0.0),
        (0.3, 0.4),
        (-0.5, 0.2),
        (-0.2, -0.6),
        (0.6, -0.3),
        (0.0, 0.7),
        (0.7, 0.0),
        (-0.8, 0.0),
    ]
    for x, y in test_pts:
        z = complex(x, y)
        w = w_map(z)
        denom = (1.0 + x) ** 2 + y * y
        w_expected = complex(2.0 * y / denom, (1.0 - x * x - y * y) / denom)
        err = abs(w - w_expected)
        max_map_err = max(max_map_err, err)
        assert err < 1e-15
        assert w.imag > 0.0, f"Im(w) not positive at z={z}: {w}"

    # Boundary mapping check
    for k in range(1, 20):
        th_up = math.pi * k / 20.0
        w_up = w_map(cmath.exp(1j * th_up))
        assert abs(w_up.imag) < 1e-14 and w_up.real > 0.0
        assert abs(w_up.real - math.tan(th_up / 2.0)) < 1e-14

        th_lo = math.pi + math.pi * k / 20.0
        w_lo = w_map(cmath.exp(1j * th_lo))
        assert abs(w_lo.imag) < 1e-14 and w_lo.real < 0.0
        assert abs(w_lo.real - math.tan(th_lo / 2.0)) < 1e-14

    # 2. Verify phi matches phi_from_w, Fourier series, Poisson integral, and nabla^2 phi = 0
    max_w_err = 0.0
    max_fourier_err = 0.0
    max_poisson_err = 0.0
    max_lap = 0.0
    h = 1e-3

    for x, y in test_pts:
        z = complex(x, y)
        r = abs(z)
        theta = math.atan2(y, x)
        val = phi(x, y, phi0)

        err_w = abs(val - phi_from_w(z, phi0))
        max_w_err = max(max_w_err, err_w)
        assert err_w < 1e-14

        err_f = abs(val - phi_fourier(r, theta, phi0, terms=300))
        max_fourier_err = max(max_fourier_err, err_f)
        assert err_f < 1e-14

        val_p = phi_poisson_quad(r, theta, phi0, n=4000)
        err_p = abs(val - val_p)
        max_poisson_err = max(max_poisson_err, err_p)
        assert err_p < 1e-11, f"Poisson mismatch at ({x}, {y}): val={val}, val_p={val_p}, err={err_p}"

        d2x = (
            -phi(x - 2 * h, y, phi0)
            + 16 * phi(x - h, y, phi0)
            - 30 * val
            + 16 * phi(x + h, y, phi0)
            - phi(x + 2 * h, y, phi0)
        ) / (12 * h * h)
        d2y = (
            -phi(x, y - 2 * h, phi0)
            + 16 * phi(x, y - h, phi0)
            - 30 * val
            + 16 * phi(x, y + h, phi0)
            - phi(x, y + 2 * h, phi0)
        ) / (12 * h * h)
        lap = abs(d2x + d2y)
        max_lap = max(max_lap, lap)
        assert lap < 1e-8, f"Laplacian too large at ({x}, {y}): {lap}"

    # 3. Verify boundary limits as r -> 1^-
    r_near = 1.0 - 1e-8
    max_bc_err = 0.0
    for th in [0.1, 0.7, math.pi / 2, 2.5, math.pi - 0.1]:
        val_up = phi(r_near * math.cos(th), r_near * math.sin(th), phi0)
        err_up = abs(val_up - phi0)
        max_bc_err = max(max_bc_err, err_up)
        assert err_up < 1e-6

        th2 = th + math.pi
        val_lo = phi(r_near * math.cos(th2), r_near * math.sin(th2), phi0)
        err_lo = abs(val_lo + phi0)
        max_bc_err = max(max_bc_err, err_lo)
        assert err_lo < 1e-6

    print("IB/2019/P3/q4D verification PASSED")
    print(f"  max Mobius map identity error     = {max_map_err:.3e}")
    print(f"  max |phi - phi_from_w|            = {max_w_err:.3e}")
    print(f"  max |phi - Fourier series|        = {max_fourier_err:.3e}")
    print(f"  max |phi - Poisson integral|      = {max_poisson_err:.3e}")
    print(f"  max discrete |nabla^2 phi|        = {max_lap:.3e}")
    print(f"  max boundary limit error (r=1-1e-8)= {max_bc_err:.3e}")


if __name__ == "__main__":
    main()
