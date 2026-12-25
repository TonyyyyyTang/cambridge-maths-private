#!/usr/bin/env python3
"""Independent pure-Python verification for IB/2021/P1/q2F (Geometry)."""

import math
import random


def f(x, y, z):
    return x * x + y * y - math.cosh(z * z)


def grad_f(x, y, z):
    return (2.0 * x, 2.0 * y, -2.0 * z * math.sinh(z * z))


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm2(a):
    return dot(a, a)


def verify_gradient_finite_diff():
    rng = random.Random(20210102)
    h = 1e-6
    max_err = 0.0
    for _ in range(100):
        x = rng.uniform(-2.0, 2.0)
        y = rng.uniform(-2.0, 2.0)
        z = rng.uniform(-1.5, 1.5)
        gx, gy, gz = grad_f(x, y, z)
        fdx = (f(x + h, y, z) - f(x - h, y, z)) / (2.0 * h)
        fdy = (f(x, y + h, z) - f(x, y - h, z)) / (2.0 * h)
        fdz = (f(x, y, z + h) - f(x, y, z - h)) / (2.0 * h)
        err = max(abs(gx - fdx), abs(gy - fdy), abs(gz - fdz))
        if err > max_err:
            max_err = err
    assert max_err < 1e-7, f"Gradient finite-difference mismatch: {max_err}"
    print(f"[PASS] Analytic grad f matches central finite differences (max err = {max_err:.3e})")


def sigma_rev(u, v):
    r = math.sqrt(math.cosh(v * v))
    return (r * math.cos(u), r * math.sin(u), v)


def sigma_rev_partials(u, v):
    ch = math.cosh(v * v)
    r = math.sqrt(ch)
    dr_dv = (v * math.sinh(v * v)) / r
    su = (-r * math.sin(u), r * math.cos(u), 0.0)
    sv = (dr_dv * math.cos(u), dr_dv * math.sin(u), 1.0)
    return su, sv


def verify_surface_sigma1():
    # 1. Non-emptiness
    assert abs(f(1.0, 0.0, 0.0)) == 0.0
    # 2. Check z-axis points (x=y=0) are never on Sigma_1
    max_f_on_z_axis = max(f(0.0, 0.0, z / 10.0) for z in range(-30, 31))
    assert max_f_on_z_axis <= -1.0 + 1e-15
    assert grad_f(0.0, 0.0, 0.0) == (0.0, 0.0, 0.0)
    assert f(0.0, 0.0, 0.0) == -1.0
    print(f"[PASS] Non-emptiness f(1,0,0)=0 and z-axis exclusion max f(0,0,z) = {max_f_on_z_axis:.6f} <= -1")

    # 3. Grid check on Sigma_1
    min_grad_norm2 = float("inf")
    min_cross_norm2 = float("inf")
    max_level_err = 0.0
    max_ortho_err = 0.0
    max_normal_id_err = 0.0
    max_fd_partial_err = 0.0
    h = 1e-6

    n_u = 64
    n_v = 61
    for iu in range(n_u):
        u = 2.0 * math.pi * iu / n_u
        for iv in range(n_v):
            v = -2.0 + 4.0 * iv / (n_v - 1)
            x, y, z = sigma_rev(u, v)
            val = abs(f(x, y, z))
            max_level_err = max(max_level_err, val)

            g = grad_f(x, y, z)
            gn2 = norm2(g)
            expected_gn2 = 4.0 * math.cosh(v * v) + 4.0 * v * v * (math.sinh(v * v) ** 2)
            assert abs(gn2 - expected_gn2) <= 1e-11 * expected_gn2
            min_grad_norm2 = min(min_grad_norm2, gn2)

            su, sv = sigma_rev_partials(u, v)
            # Finite-difference check for su, sv
            p_up = sigma_rev(u + h, v)
            p_um = sigma_rev(u - h, v)
            p_vp = sigma_rev(u, v + h)
            p_vm = sigma_rev(u, v - h)
            for k in range(3):
                max_fd_partial_err = max(
                    max_fd_partial_err,
                    abs(su[k] - (p_up[k] - p_um[k]) / (2.0 * h)),
                    abs(sv[k] - (p_vp[k] - p_vm[k]) / (2.0 * h)),
                )

            c = cross(su, sv)
            cn2 = norm2(c)
            min_cross_norm2 = min(min_cross_norm2, cn2)

            # Tangent vectors must be orthogonal to grad f, and su x sv = 0.5 * grad f
            max_ortho_err = max(max_ortho_err, abs(dot(g, su)), abs(dot(g, sv)))
            for k in range(3):
                max_normal_id_err = max(max_normal_id_err, abs(c[k] - 0.5 * g[k]))

    assert max_level_err < 1e-13, f"Level set error too large: {max_level_err}"
    assert min_grad_norm2 >= 4.0 - 1e-12, f"min ||grad f||^2 below 4: {min_grad_norm2}"
    assert min_cross_norm2 >= 1.0 - 1e-12, f"min ||su x sv||^2 below 1: {min_cross_norm2}"
    assert max_ortho_err < 1e-12, f"Orthogonality error: {max_ortho_err}"
    assert max_normal_id_err < 1e-12, f"Normal identity error: {max_normal_id_err}"
    assert max_fd_partial_err < 1e-7, f"Partial derivative FD error: {max_fd_partial_err}"

    print(
        f"[PASS] Sigma_1 grid ({n_u}x{n_v} pts): max |f|={max_level_err:.2e}, "
        f"min ||grad f||^2={min_grad_norm2:.6f} (>=4), "
        f"min ||su x sv||^2={min_cross_norm2:.6f} (>=1)"
    )
    print(
        f"[PASS] Tangent/normal checks: max |grad f . tangent|={max_ortho_err:.2e}, "
        f"max ||su x sv - 0.5 grad f||_inf={max_normal_id_err:.2e}, "
        f"max partial FD err={max_fd_partial_err:.2e}"
    )


def verify_local_graph_charts():
    # Chart 1 near p = (1, 0, 0): f_x(p) = 2 != 0, x = g1(y, z) = sqrt(cosh(z^2) - y^2)
    def g1(y, z):
        return math.sqrt(math.cosh(z * z) - y * y)

    # Chart 2 near q = (0, sqrt(cosh(1)), 1): f_z(q) = -2 sinh(1) != 0 and f_y(q) != 0
    # z = g2(x, y) = sqrt(acosh(x^2 + y^2)) on x^2 + y^2 > 1
    def g2(x, y):
        return math.sqrt(math.acosh(x * x + y * y))

    # Chart 3 near q = (0, sqrt(cosh(1)), 1): y = g3(x, z) = sqrt(cosh(z^2) - x^2)
    def g3(x, z):
        return math.sqrt(math.cosh(z * z) - x * x)

    # Check chart 1 near (1, 0, 0)
    for y in (-0.5, -0.2, 0.0, 0.3, 0.5):
        for z in (-0.5, 0.0, 0.4):
            x = g1(y, z)
            assert abs(f(x, y, z)) < 1e-14
            fx, fy, fz = grad_f(x, y, z)
            # Implicit derivatives: dg1/dy = -fy/fx, dg1/dz = -fz/fx
            dg1_dy = -y / x
            dg1_dz = (z * math.sinh(z * z)) / x
            assert abs(dg1_dy - (-fy / fx)) < 1e-14
            assert abs(dg1_dz - (-fz / fx)) < 1e-14
            tau_u = (dg1_dy, 1.0, 0.0)
            tau_v = (dg1_dz, 0.0, 1.0)
            c = cross(tau_u, tau_v)
            assert abs(c[0] - 1.0) < 1e-14
            for k, gk in enumerate((fx, fy, fz)):
                assert abs(c[k] - gk / fx) < 1e-14

    # Check transition map between Chart 2 (z = g2(x,y)) and Chart 3 (y = g3(x,z)) near q
    q_y = math.sqrt(math.cosh(1.0))
    for dx in (-0.2, 0.0, 0.2):
        for dy in (-0.1, 0.0, 0.1):
            x = dx
            y = q_y + dy
            z = g2(x, y)
            assert abs(f(x, y, z)) < 1e-14
            # Transition pi_2(sigma_2(x,y)) = (x, g2(x,y)), inverse pi_3(sigma_3(x,z)) = (x, g3(x,z))
            y_back = g3(x, z)
            assert abs(y_back - y) < 1e-14

    print("[PASS] Local IFT graph charts, implicit derivatives, and chart transition inverse verified")


def verify_open_disc_counterexample():
    # Sigma = {(x, y, 0) : x^2 + y^2 < 1}
    def in_open_disc(p):
        x, y, z = p
        return z == 0.0 and (x * x + y * y < 1.0)

    # Global parametrization sigma(u, v) = (u, v, 0) has rank 2 everywhere
    su = (1.0, 0.0, 0.0)
    sv = (0.0, 1.0, 0.0)
    assert cross(su, sv) == (0.0, 0.0, 1.0)

    # Sequence p_n = (1 - 1/n, 0, 0) in Sigma converging to (1, 0, 0) not in Sigma
    limit_pt = (1.0, 0.0, 0.0)
    assert not in_open_disc(limit_pt)
    for n in (1, 2, 10, 100, 10000, 1000000):
        pn = (1.0 - 1.0 / n, 0.0, 0.0)
        assert in_open_disc(pn)
        dist = math.sqrt(sum((pn[k] - limit_pt[k]) ** 2 for k in range(3)))
        assert abs(dist - 1.0 / n) < 1e-15

    # Smooth Whitney-type function whose zero set is the CLOSED unit disc \overline{Sigma}
    def smooth_closed_disc_fn(x, y, z):
        r2 = x * x + y * y
        radial = 0.0 if r2 <= 1.0 else math.exp(-1.0 / (r2 - 1.0))
        return z * z + radial

    assert smooth_closed_disc_fn(0.5, 0.3, 0.0) == 0.0
    assert smooth_closed_disc_fn(1.0, 0.0, 0.0) == 0.0  # boundary forced into f^{-1}(0)
    assert smooth_closed_disc_fn(1.01, 0.0, 0.0) > 0.0
    assert smooth_closed_disc_fn(0.0, 0.0, 0.01) > 0.0

    print("[PASS] Open unit disc counterexample & Whitney closed-disc illustration verified")


if __name__ == "__main__":
    verify_gradient_finite_diff()
    verify_surface_sigma1()
    verify_local_graph_charts()
    verify_open_disc_counterexample()
    print("ALL CHECKS PASSED")
