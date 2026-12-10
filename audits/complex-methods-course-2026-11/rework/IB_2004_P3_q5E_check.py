"""Independent verification for IB/2004/P3/q5E (Further Analysis / Complex Methods)."""

import cmath
import math


def gl5_integral(func, a, b, panels=200):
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


def main():
    # Parametrize the four anticlockwise edges of the square [-1, 1] x [-1, 1]
    edges = [
        ("E1 (right)", lambda t: 1.0 + 1j * t, lambda t: 1j),
        ("E2 (top)", lambda t: -t + 1j, lambda t: -1.0),
        ("E3 (left)", lambda t: -1.0 - 1j * t, lambda t: -1j),
        ("E4 (bottom)", lambda t: t - 1j, lambda t: 1.0),
    ]

    edge_values = []
    for name, gamma, dgamma in edges:
        val = gl5_integral(lambda t, g=gamma, dg=dgamma: dg(t) / g(t), -1.0, 1.0, panels=200)
        edge_values.append(val)
        err = abs(val - 0.5j * math.pi)
        assert err < 1e-14, f"Edge {name} integral mismatch: {val} vs {0.5j * math.pi}"

    # Verify all four edge integrals are mutually equal
    for k in range(1, 4):
        assert abs(edge_values[k] - edge_values[0]) < 1e-14

    # Verify full square contour integral equals 2*pi*i
    total_square = sum(edge_values)
    assert abs(total_square - 2j * math.pi) < 1e-13

    # Verify circle contour integral (radius r = 0.5) equals 2*pi*i
    r = 0.5
    circle_val = gl5_integral(
        lambda th: (1j * r * cmath.exp(1j * th)) / (r * cmath.exp(1j * th)),
        0.0,
        2.0 * math.pi,
        panels=100,
    )
    assert abs(circle_val - 2j * math.pi) < 1e-13

    # Verify real and imaginary parts of E1 integral
    real_part = gl5_integral(lambda t: t / (1.0 + t * t), -1.0, 1.0, panels=200).real
    imag_part = gl5_integral(lambda t: 1.0 / (1.0 + t * t), -1.0, 1.0, panels=200).real
    assert abs(real_part - 0.0) < 1e-15
    assert abs(imag_part - 0.5 * math.pi) < 1e-14

    # Verify scale/rotation invariance of dz/z for an arbitrary alpha != 0
    alpha = 1.7 - 2.3j
    scaled_val = gl5_integral(lambda t: (alpha * 1j) / (alpha * (1.0 + 1j * t)), -1.0, 1.0, panels=200)
    assert abs(scaled_val - edge_values[0]) < 1e-14

    print("PASS: All four square edge integrals equal i*pi/2, total contour integral equals 2*pi*i")
    print(f"PASS: int_-1^1 dt/(1+t^2) = {imag_part:.15f}, pi/2 = {0.5 * math.pi:.15f}, err = {abs(imag_part - 0.5 * math.pi):.2e}")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
