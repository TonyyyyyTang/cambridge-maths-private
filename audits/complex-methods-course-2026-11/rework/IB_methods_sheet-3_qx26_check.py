#!/usr/bin/env python3
"""Independent verification for IB/methods/sheet-3/qx26."""

import cmath
import math


def f_alpha_formula(alpha: float, x: float) -> complex:
    """Closed-form inverse Fourier transform f_alpha(x)."""
    denom = alpha * alpha + x * x
    if denom == 0.0:
        return 0.0j
    num = alpha * math.cosh(alpha) * math.sin(x) - x * math.cos(x) * math.sinh(alpha)
    return 2.0j * num / (math.pi * denom)


def f_alpha_integral(alpha: float, x: float, n: int = 400) -> complex:
    """Direct composite Simpson quadrature of (1/(2*pi)) * int_{-1}^1 (e^{k*alpha}-e^{-k*alpha}) e^{i*k*x} dk."""
    assert n % 2 == 0
    a, b = -1.0, 1.0
    h = (b - a) / n

    def integrand(k: float) -> complex:
        return (math.exp(k * alpha) - math.exp(-k * alpha)) * cmath.exp(1j * k * x)

    total = integrand(a) + integrand(b)
    for j in range(1, n):
        k = a + j * h
        total += (4.0 if j % 2 == 1 else 2.0) * integrand(k)
    return (h / 3.0) * total / (2.0 * math.pi)


def psi(x: float, y: float) -> complex:
    """Solution psi(x, y) = f_{1-y}(x) to Laplace's equation in the strip 0 <= y <= 1."""
    return f_alpha_formula(1.0 - y, x)


def psi_holomorphic_form(x: float, y: float) -> complex:
    """Alternative form (2i/pi) * Im(sinh(1 + i*z) / (1 + i*z)) with z = x + i*y."""
    w = (1.0 - y) + 1j * x
    if abs(w) < 1e-12:
        g = 1.0 + w * w / 6.0
    else:
        g = cmath.sinh(w) / w
    return (2.0j / math.pi) * g.imag


def test_inverse_fourier_transform() -> float:
    alphas = [-2.3, -1.0, -0.25, 0.0, 0.4, 1.0, 1.7]
    xs = [-7.5, -2.0, -0.3, 0.0, 0.5, 1.0, 3.14159, 8.2]
    max_err = 0.0
    for alpha in alphas:
        for x in xs:
            val_closed = f_alpha_formula(alpha, x)
            val_quad = f_alpha_integral(alpha, x, n=4000)
            err = abs(val_closed - val_quad)
            max_err = max(max_err, err)
            assert err < 1e-11, f"Mismatch at alpha={alpha}, x={x}: {err}"
    return max_err


def test_laplace_and_boundary_conditions() -> tuple[float, float, float]:
    # 1. Discrete Laplacian using 4th-order central differences
    h = 1e-3
    max_lap = 0.0
    max_holo_diff = 0.0
    xs = [-5.0, -1.7, -0.2, 0.0, 0.35, 1.4, 4.2]
    ys = [0.05, 0.25, 0.5, 0.75, 0.95]
    for x in xs:
        for y in ys:
            # 4th-order 2nd derivative: (-f(x-2h)+16f(x-h)-30f(x)+16f(x+h)-f(x+2h))/(12 h^2)
            d2x = (
                -psi(x - 2 * h, y)
                + 16 * psi(x - h, y)
                - 30 * psi(x, y)
                + 16 * psi(x + h, y)
                - psi(x + 2 * h, y)
            ) / (12 * h * h)
            d2y = (
                -psi(x, y - 2 * h)
                + 16 * psi(x, y - h)
                - 30 * psi(x, y)
                + 16 * psi(x, y + h)
                - psi(x, y + 2 * h)
            ) / (12 * h * h)
            lap = abs(d2x + d2y)
            max_lap = max(max_lap, lap)
            assert lap < 1e-8, f"Laplacian nonzero at ({x}, {y}): {lap}"

            holo_err = abs(psi(x, y) - psi_holomorphic_form(x, y))
            max_holo_diff = max(max_holo_diff, holo_err)
            assert holo_err < 1e-14, f"Holomorphic form mismatch at ({x}, {y}): {holo_err}"

    # 2. Boundary conditions at y = 0 and y = 1
    max_bc_err = 0.0
    for x in [-10.0, -1.2, 0.0, 0.7, 3.3, 12.0]:
        err0 = abs(psi(x, 0.0) - f_alpha_formula(1.0, x))
        err1 = abs(psi(x, 1.0))
        max_bc_err = max(max_bc_err, err0, err1)
        assert err0 < 1e-15, f"BC y=0 failed at x={x}: {err0}"
        assert err1 < 1e-15, f"BC y=1 failed at x={x}: {err1}"

    # 3. Removable singularity continuity near (x, y) = (0, 1)
    for eps in [1e-2, 1e-4, 1e-6]:
        for dx, dy in [(eps, -eps), (0.0, -eps), (eps, -2 * eps), (-3 * eps, -eps)]:
            val = psi(dx, 1.0 + dy)
            # Leading term is (2i/(3*pi)) * alpha * x where alpha = -dy
            expected = (2.0j / (3.0 * math.pi)) * (-dy) * dx
            assert abs(val - expected) < 1e-1 * (eps**2) + 1e-14

    # 4. Decay as |x| -> infinity
    for y in [0.0, 0.3, 0.8]:
        val_large = abs(psi(1000.0, y))
        assert val_large < 1e-3, f"Unexpectedly slow decay at y={y}: {val_large}"

    return max_lap, max_holo_diff, max_bc_err


def main() -> None:
    max_ft_err = test_inverse_fourier_transform()
    max_lap, max_holo_diff, max_bc_err = test_laplace_and_boundary_conditions()
    print("IB/methods/sheet-3/qx26 verification PASSED")
    print(f"  max inverse FT quadrature error   = {max_ft_err:.3e}")
    print(f"  max discrete |nabla^2 psi|        = {max_lap:.3e}")
    print(f"  max holomorphic identity error    = {max_holo_diff:.3e}")
    print(f"  max boundary condition error      = {max_bc_err:.3e}")


if __name__ == "__main__":
    main()
