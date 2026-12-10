#!/usr/bin/env python3
"""Independent verification script for IB/2002/P1/q16B.

Verifies:
1. Part (a): Angle preservation (magnitude & orientation) for analytic f with f'(z0) != 0
   on concrete smooth curves passing through z0.
2. Part (b):
   - w1(z) = (1+z)/(1-z) maps D cap H bijectively onto sector S = {0 < Im(w1) < Re(w1)}.
   - w(z) = ((1+z)/(1-z))^4 maps D cap H bijectively onto H = {Im(w) > 0}.
   - F(z) = ((1+z)^4 - i(1-z)^4) / ((1+z)^4 + i(1-z)^4) maps D cap H bijectively onto {|zeta| < 1}.
   - Explicit inverse maps confirm surjectivity onto H and {|zeta| < 1}.
   - Boundary segments map to R_{>0}, R_{<0} (under w) and unit circle (under F).
   - Cauchy-Riemann equations and non-vanishing derivative on D cap H.
"""

import cmath
import math


def wrap_angle(a):
    """Wrap angle to (-pi, pi]."""
    return (a + math.pi) % (2.0 * math.pi) - math.pi


def check_part_a():
    # Test function f(z) = exp(z) + 0.5*z^3 at z0 = 0.4 + 0.7j
    def f(z):
        return cmath.exp(z) + 0.5 * z**3

    def df(z):
        return cmath.exp(z) + 1.5 * z**2

    z0 = 0.4 + 0.7j
    assert abs(df(z0)) > 1e-3

    # Pair of smooth curves passing through z0 at t = 0
    def g1(t):
        return z0 + (1.0 + 0.5j) * t + (0.3 - 0.2j) * t**2

    def g2(t):
        return z0 + (-0.4 + 1.2j) * t + (0.1 + 0.4j) * t**3

    h = 1e-7
    dg1 = (g1(h) - g1(-h)) / (2.0 * h)
    dg2 = (g2(h) - g2(-h)) / (2.0 * h)
    dfg1 = (f(g1(h)) - f(g1(-h))) / (2.0 * h)
    dfg2 = (f(g2(h)) - f(g2(-h))) / (2.0 * h)

    theta_in = wrap_angle(cmath.phase(dg2) - cmath.phase(dg1))
    theta_out = wrap_angle(cmath.phase(dfg2) - cmath.phase(dfg1))
    assert abs(wrap_angle(theta_out - theta_in)) < 1e-8

    # Also verify each tangent rotates by arg(f'(z0)) and scales by |f'(z0)|
    assert abs(dfg1 - df(z0) * dg1) < 1e-7
    assert abs(dfg2 - df(z0) * dg2) < 1e-7
    print("[PASS] Part (a): Angle preservation and tangent scaling/rotation verified")


def in_D_cap_H(z, tol=0.0):
    return (z.imag > tol) and (abs(z + 1j) < math.sqrt(2.0) - tol)


def w1(z):
    return (1.0 + z) / (1.0 - z)


def w_map(z):
    return w1(z) ** 4


def F_map(z):
    num = (1.0 + z) ** 4 - 1j * (1.0 - z) ** 4
    den = (1.0 + z) ** 4 + 1j * (1.0 - z) ** 4
    return num / den


def w_inv(w):
    # w in H => arg(w) in (0, pi) => principal 4th root has arg in (0, pi/4)
    r = abs(w) ** 0.25
    phi = cmath.phase(w)
    assert 0.0 < phi < math.pi
    u = r * cmath.exp(1j * phi / 4.0)
    return (u - 1.0) / (u + 1.0)


def F_inv(zeta):
    w = 1j * (1.0 + zeta) / (1.0 - zeta)
    return w_inv(w)


def check_part_b_forward():
    count = 0
    for ix in range(-99, 100, 4):
        x = ix / 100.0
        y_max = math.sqrt(2.0 - x * x) - 1.0
        for iy in range(1, 20):
            y = y_max * iy / 20.0
            z = complex(x, y)
            assert in_D_cap_H(z)
            u = w1(z)
            # Must lie in 0 < Im(u) < Re(u)
            assert u.imag > 0.0 and u.imag < u.real, f"w1({z})={u} outside sector"
            w = w_map(z)
            assert w.imag > 0.0, f"w({z})={w} outside H"
            zeta = F_map(z)
            assert abs(zeta) < 1.0, f"F({z})={zeta} outside unit disc"
            # Check consistency with (w - i)/(w + i)
            assert abs(zeta - (w - 1j) / (w + 1j)) < 1e-13
            count += 1
    print(f"[PASS] Part (b) forward mapping verified on {count} interior points of D cap H")


def check_part_b_inverse():
    # Test surjectivity onto H
    h_count = 0
    for r in (0.05, 0.3, 1.0, 3.5, 20.0):
        for k in range(1, 20):
            phi = math.pi * k / 20.0
            w = r * cmath.exp(1j * phi)
            z = w_inv(w)
            assert in_D_cap_H(z), f"w_inv({w})={z} not in D cap H"
            assert abs(w_map(z) - w) < 1e-11
            h_count += 1

    # Test surjectivity onto open unit disc
    d_count = 0
    for r in (0.0, 0.1, 0.4, 0.75, 0.95):
        n_ang = 1 if r == 0.0 else 24
        for k in range(n_ang):
            ang = 2.0 * math.pi * k / n_ang
            zeta = r * cmath.exp(1j * ang)
            z = F_inv(zeta)
            assert in_D_cap_H(z), f"F_inv({zeta})={z} not in D cap H"
            assert abs(F_map(z) - zeta) < 1e-11
            d_count += 1
    print(f"[PASS] Part (b) inverse maps verified on {h_count} points of H and {d_count} points of D(0,1)")


def check_part_b_boundary_and_special():
    # Special points
    z_top = 1j * (math.sqrt(2.0) - 1.0)
    assert abs(w1(z_top) - cmath.exp(1j * math.pi / 4.0)) < 1e-14
    assert abs(w_map(z_top) - (-1.0)) < 1e-14
    assert abs(F_map(z_top) - 1j) < 1e-14

    z_zero = 1j * math.tan(math.pi / 16.0)
    assert in_D_cap_H(z_zero)
    assert abs(w_map(z_zero) - 1j) < 1e-14
    assert abs(F_map(z_zero)) < 1e-14

    # Boundary 1: real segment (-1, 1) -> w in (0, +inf), |F| = 1
    for k in range(-9, 10):
        x = k / 10.0
        w = w_map(x)
        assert abs(w.imag) < 1e-14 and w.real > 0.0
        assert abs(abs(F_map(x)) - 1.0) < 1e-14

    # Boundary 2: upper circular arc of |z+i|=sqrt(2), y>0 -> w in (-inf, 0), |F| = 1
    for k in range(1, 20):
        ang = math.pi / 4.0 + (math.pi / 2.0) * (k / 20.0)
        z = -1j + math.sqrt(2.0) * cmath.exp(1j * ang)
        assert z.imag > 0.0
        u = w1(z)
        assert abs(u.real - u.imag) < 1e-12 * max(1.0, abs(u)) and u.real > 0.0
        w = w_map(z)
        assert abs(w.imag) < 1e-12 * max(1.0, abs(w)) and w.real < 0.0
        assert abs(abs(F_map(z)) - 1.0) < 1e-12

    # Cauchy-Riemann and non-vanishing derivatives at sample interior points
    h = 1e-7
    for z in (0.2j, 0.3 + 0.1j, -0.5 + 0.15j, z_zero):
        for fn, name in ((w_map, "w"), (F_map, "F")):
            df_dx = (fn(z + h) - fn(z - h)) / (2.0 * h)
            df_dy = (fn(z + 1j * h) - fn(z - 1j * h)) / (2.0 * h)
            # Cauchy-Riemann: df/dx == -i * df/dy
            assert abs(df_dx - (-1j * df_dy)) < 1e-7, f"CR failed for {name} at {z}"
            assert abs(df_dx) > 1e-3, f"Derivative vanished for {name} at {z}"
    print("[PASS] Part (b) boundary correspondence, special points, Cauchy-Riemann, and non-zero derivatives verified")


if __name__ == "__main__":
    check_part_a()
    check_part_b_forward()
    check_part_b_inverse()
    check_part_b_boundary_and_special()
    print("ALL CHECKS PASSED for IB/2002/P1/q16B")
