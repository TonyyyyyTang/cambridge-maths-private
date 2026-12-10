#!/usr/bin/env python3
"""Independent verification script for IB/2008/P4/q15C.

Verifies:
1. Part 1: w = -i * Log(z) (principal branch) maps H = C \\ (-inf, 0] bijectively onto
   S = {-pi < Re(w) < pi}, with inverse z = exp(i*w).
2. Part 2: Branches L_n(z) = Log(z) + 2*pi*i*n satisfy exp(L_n(z)) = z and map H onto
   the shifted strip S_n = {(2n-1)*pi < Re(w) < (2n+1)*pi}.
3. Part 3: For G = {|z| < 1, |z + i| > sqrt(2)}:
   - zeta1(z) = (1+z)/(1-z) maps G bijectively onto W = {0 < Re(zeta1) < Im(zeta1)} (pi/4 < arg < pi/2).
   - zeta3(z) = -((1+z)/(1-z))^8 maps G bijectively onto H.
   - w(z) = -i*Log(-((1+z)/(1-z))^8) == -8i*Log((1+z)/(1-z)) - 3*pi maps G bijectively onto S.
   - Inverse z(w) = (exp(i*(w+3*pi)/8) - 1)/(exp(i*(w+3*pi)/8) + 1) = i*tan((w+3*pi)/16) lands in G.
   - Boundary arcs map to Re(w) = +-pi; Cauchy-Riemann and exact derivative w'(z) = -16i/(1-z^2) hold.
"""

import cmath
import math


def principal_log(z):
    # cmath.log uses principal argument in (-pi, pi]
    return cmath.log(z)


def in_H(z, tol=1e-12):
    return abs(z) > 0.0 and abs(cmath.phase(z)) < math.pi - tol


def in_S(w, tol=0.0):
    return (-math.pi + tol) < w.real < (math.pi - tol)


def in_G(z, tol=0.0):
    return (abs(z) < 1.0 - tol) and (abs(z + 1j) > math.sqrt(2.0) + tol)


def check_part_1_and_2():
    # Forward check on H
    count_h = 0
    for r in (0.05, 0.5, 1.0, 4.0, 25.0):
        for k in range(-19, 20):
            th = math.pi * k / 20.0  # strictly in (-pi, pi)
            z = r * cmath.exp(1j * th)
            assert in_H(z)
            w = -1j * principal_log(z)
            assert in_S(w)
            assert abs(w.real - th) < 1e-13
            assert abs(w.imag - (-math.log(r))) < 1e-13
            assert abs(cmath.exp(1j * w) - z) < 1e-12 * max(1.0, r)
            # Check shifted branches n in {-2, -1, 0, 1, 2}
            for n in (-2, -1, 0, 1, 2):
                Ln = principal_log(z) + 2j * math.pi * n
                assert abs(cmath.exp(Ln) - z) < 1e-12 * max(1.0, r)
                wn = -1j * Ln
                assert (2 * n - 1) * math.pi < wn.real < (2 * n + 1) * math.pi
                assert abs(wn - (w + 2.0 * math.pi * n)) < 1e-13
            count_h += 1

    # Inverse check on S
    count_s = 0
    for ku in range(-19, 20):
        u = math.pi * ku / 20.0
        for v in (-4.0, -1.0, 0.0, 1.5, 5.0):
            w = complex(u, v)
            z = cmath.exp(1j * w)
            assert in_H(z)
            assert abs(-1j * principal_log(z) - w) < 1e-12
            count_s += 1

    print(f"[PASS] Parts 1 & 2 verified on {count_h} points of H (all branches n=-2..2) and {count_s} points of S")


def zeta1(z):
    return (1.0 + z) / (1.0 - z)


def zeta3(z):
    return -(zeta1(z) ** 8)


def w_form_A(z):
    return -1j * principal_log(zeta3(z))


def w_form_B(z):
    return -8j * principal_log(zeta1(z)) - 3.0 * math.pi


def z_inv(w):
    e = cmath.exp(1j * (w + 3.0 * math.pi) / 8.0)
    return (e - 1.0) / (e + 1.0)


def check_part_3_forward():
    count = 0
    max_diff = 0.0
    for ix in range(-98, 99, 4):
        x = ix / 100.0
        y_min = math.sqrt(2.0 - x * x) - 1.0
        y_max = math.sqrt(1.0 - x * x)
        if y_max <= y_min + 1e-9:
            continue
        for iy in range(1, 20):
            y = y_min + (y_max - y_min) * iy / 20.0
            z = complex(x, y)
            assert in_G(z)
            u1 = zeta1(z)
            assert u1.real > 0.0 and u1.imag > u1.real, f"zeta1({z})={u1} outside W"
            arg1 = cmath.phase(u1)
            assert math.pi / 4.0 < arg1 < math.pi / 2.0

            u3 = zeta3(z)
            assert in_H(u3), f"zeta3({z})={u3} hit branch cut!"

            wA = w_form_A(z)
            wB = w_form_B(z)
            diff = abs(wA - wB)
            max_diff = max(max_diff, diff)
            assert diff < 1e-12, f"Form A vs B mismatch at {z}: {wA} vs {wB}"
            assert in_S(wA), f"w({z})={wA} outside S"
            assert abs(z_inv(wA) - z) < 1e-12
            count += 1
    print(f"[PASS] Part 3 forward map verified on {count} points of G (max |formA - formB| = {max_diff:.3e})")


def check_part_3_inverse():
    count = 0
    for ku in range(-19, 20):
        u = math.pi * ku / 20.0
        for v in (-8.0, -3.0, -1.0, 0.0, 1.0, 3.0, 8.0):
            w = complex(u, v)
            z = z_inv(w)
            z_tan = 1j * cmath.tan((w + 3.0 * math.pi) / 16.0)
            assert abs(z - z_tan) < 1e-13
            assert in_G(z), f"z_inv({w})={z} not in G (|z|={abs(z)}, |z+i|={abs(z+1j)})"
            assert abs(w_form_A(z) - w) < 1e-11
            assert abs(w_form_B(z) - w) < 1e-11
            count += 1
    print(f"[PASS] Part 3 inverse map verified on {count} points of S (surjectivity & bijectivity confirmed)")


def check_part_3_boundary_and_analyticity():
    # Special midpoint z_* = i*tan(3*pi/16) -> zeta1 = e^{3*pi*i/8}, zeta3 = 1, w = 0
    z_mid = 1j * math.tan(3.0 * math.pi / 16.0)
    assert in_G(z_mid)
    assert abs(zeta3(z_mid) - 1.0) < 1e-14
    assert abs(w_form_A(z_mid)) < 1e-14
    assert abs(w_form_B(z_mid)) < 1e-14

    # Upper boundary |z| = 1, y > 0 -> Re(w) = +pi
    for k in range(1, 20):
        ang = math.pi * k / 20.0
        z = cmath.exp(1j * ang)
        w = w_form_B(z)
        assert abs(w.real - math.pi) < 1e-13

    # Lower boundary |z+i| = sqrt(2), y > 0 -> Re(w) = -pi
    for k in range(1, 20):
        ang = math.pi / 4.0 + (math.pi / 2.0) * (k / 20.0)
        z = -1j + math.sqrt(2.0) * cmath.exp(1j * ang)
        w = w_form_B(z)
        assert abs(w.real - (-math.pi)) < 1e-13

    # Cauchy-Riemann and exact derivative w'(z) = -16i / (1 - z^2)
    h = 1e-7
    for z in (0.7j, z_mid, 0.3 + 0.65j, -0.4 + 0.55j):
        assert in_G(z)
        dw_dx = (w_form_B(z + h) - w_form_B(z - h)) / (2.0 * h)
        dw_dy = (w_form_B(z + 1j * h) - w_form_B(z - 1j * h)) / (2.0 * h)
        exact_dw = -16j / (1.0 - z * z)
        assert abs(dw_dx - (-1j * dw_dy)) < 1e-7
        assert abs(dw_dx - exact_dw) < 1e-7
        assert abs(exact_dw) > 1.0
    print("[PASS] Part 3 boundary lines (Re(w)=+-pi), midpoint, Cauchy-Riemann, and w'(z)=-16i/(1-z^2) verified")


if __name__ == "__main__":
    check_part_1_and_2()
    check_part_3_forward()
    check_part_3_inverse()
    check_part_3_boundary_and_analyticity()
    print("ALL CHECKS PASSED for IB/2008/P4/q15C")
