#!/usr/bin/env python3
"""
Independent pure-Python verification for IB/2009/P4/q12G.
Verifies:
1. Gaussian curvature formula for a smooth graph z = f(x, y):
       K = (f_xx * f_yy - f_xy^2) / (1 + f_x^2 + f_y^2)^2
   against independent first-principles computation of I = (E, F, G),
   unit normal n, II = (L, M, N), and K = det(I^{-1} II) via 4th-order
   finite differences across multiple test surfaces (sphere, hyperbolic paraboloid,
   cylinder, general smooth function) plus SO(3) rigid-motion invariance.
2. Compact surface without boundary:
   - Height-maximum argument yields K(p_0) >= 0 (and can attain K = 0 on a flat-topped
     quartic surface x^4 + y^4 + z^4 = 1 at (0,0,1)).
   - Max-radius argument (global maximum of ||p||^2 at distance R > 0) yields the
     strictly positive lower bound K(p_0) >= 1/R^2 > 0 on ellipsoid, quartic surface,
     and torus of revolution.
3. Standard torus of revolution (R=2, r=1):
   - Regularity (||grad F||^2 == 4 != 0) and compactness bounds.
   - Direct computation of I, II and K(u, v) = cos(v) / (2 + cos(v)) across a grid.
   - Cross-check of K at outer equator (3,0,0) -> +1/3 > 0 and inner equator (1,0,0) -> -1 < 0
     using the Part 1 graph formula x = f(y, z).
   - Numerical Gauss-Bonnet integral int_{T^2} K dA == 0.
"""

import math
import random


# ---------------- 3D Vector & Finite-Difference Helpers ----------------

def vadd(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vsub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vscale(s, a):
    return (s * a[0], s * a[1], s * a[2])


def vdot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vcross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def vnorm(a):
    return math.sqrt(vdot(a, a))


def gauss_curvature_from_param(sigma, u: float, v: float, h: float = 2e-3) -> float:
    """
    Compute Gaussian curvature K = (L*N - M^2) / (E*G - F^2) directly from a smooth
    parametrization sigma(u, v) -> (x, y, z) using 4th-order central finite differences.
    """
    def d1_u(f, u0, v0):
        a = f(u0 + 2 * h, v0)
        b = f(u0 + h, v0)
        c = f(u0 - h, v0)
        d = f(u0 - 2 * h, v0)
        return tuple((-a[i] + 8 * b[i] - 8 * c[i] + d[i]) / (12.0 * h) for i in range(3))

    def d1_v(f, u0, v0):
        a = f(u0, v0 + 2 * h)
        b = f(u0, v0 + h)
        c = f(u0, v0 - h)
        d = f(u0, v0 - 2 * h)
        return tuple((-a[i] + 8 * b[i] - 8 * c[i] + d[i]) / (12.0 * h) for i in range(3))

    def d2_uu(f, u0, v0):
        a = f(u0 + 2 * h, v0)
        b = f(u0 + h, v0)
        c = f(u0, v0)
        d = f(u0 - h, v0)
        e = f(u0 - 2 * h, v0)
        return tuple((-a[i] + 16 * b[i] - 30 * c[i] + 16 * d[i] - e[i]) / (12.0 * h * h) for i in range(3))

    def d2_vv(f, u0, v0):
        a = f(u0, v0 + 2 * h)
        b = f(u0, v0 + h)
        c = f(u0, v0)
        d = f(u0, v0 - h)
        e = f(u0, v0 - 2 * h)
        return tuple((-a[i] + 16 * b[i] - 30 * c[i] + 16 * d[i] - e[i]) / (12.0 * h * h) for i in range(3))

    def d2_uv(f, u0, v0):
        # 4th-order mixed partial via 4th-order u-derivative of 4th-order v-derivative
        p2 = d1_v(f, u0 + 2 * h, v0)
        p1 = d1_v(f, u0 + h, v0)
        m1 = d1_v(f, u0 - h, v0)
        m2 = d1_v(f, u0 - 2 * h, v0)
        return tuple((-p2[i] + 8 * p1[i] - 8 * m1[i] + m2[i]) / (12.0 * h) for i in range(3))

    su = d1_u(sigma, u, v)
    sv = d1_v(sigma, u, v)
    suu = d2_uu(sigma, u, v)
    suv = d2_uv(sigma, u, v)
    svv = d2_vv(sigma, u, v)

    E = vdot(su, su)
    F = vdot(su, sv)
    G = vdot(sv, sv)
    cr = vcross(su, sv)
    W = vnorm(cr)
    assert W > 1e-12
    n = vscale(1.0 / W, cr)

    L = vdot(suu, n)
    M = vdot(suv, n)
    N = vdot(svv, n)
    return (L * N - M * M) / (E * G - F * F)


def graph_K_formula(fx: float, fy: float, fxx: float, fxy: float, fyy: float) -> float:
    return (fxx * fyy - fxy * fxy) / ((1.0 + fx * fx + fy * fy) ** 2)


def random_so3(rng: random.Random):
    """Generate a deterministic pseudo-random rotation matrix Q in SO(3) via QR on 3 vectors."""
    def rvec():
        return (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
    u1 = rvec()
    e1 = vscale(1.0 / vnorm(u1), u1)
    u2 = rvec()
    u2 = vsub(u2, vscale(vdot(u2, e1), e1))
    e2 = vscale(1.0 / vnorm(u2), u2)
    e3 = vcross(e1, e2)
    # Rows e1, e2, e3 form an orthogonal matrix of det +1
    return (e1, e2, e3)


def matvec(Q, p):
    return (vdot(Q[0], p), vdot(Q[1], p), vdot(Q[2], p))


def main():
    rng = random.Random(20090412)

    print("=== 1. Graph Gaussian Curvature Formula Verification ===")
    # 1a. Hemisphere of radius R = 3.5 -> K == 1/R^2
    R_sph = 3.5
    f_sph = lambda x, y: math.sqrt(R_sph * R_sph - x * x - y * y)
    max_err_sph = 0.0
    for _ in range(15):
        r = rng.uniform(0.0, 2.5)
        ang = rng.uniform(0.0, 2.0 * math.pi)
        x, y = r * math.cos(ang), r * math.sin(ang)
        s = f_sph(x, y)
        fx, fy = -x / s, -y / s
        fxx = -(s * s + x * x) / (s ** 3)
        fyy = -(s * s + y * y) / (s ** 3)
        fxy = -(x * y) / (s ** 3)
        K_form = graph_K_formula(fx, fy, fxx, fxy, fyy)
        K_num = gauss_curvature_from_param(lambda u, v: (u, v, f_sph(u, v)), x, y)
        K_exact = 1.0 / (R_sph * R_sph)
        max_err_sph = max(max_err_sph, abs(K_form - K_exact), abs(K_num - K_exact))
    assert max_err_sph < 1e-8
    print(f"  Sphere graph (R={R_sph}): max |K - 1/R^2| = {max_err_sph:.2e}")

    # 1b. Hyperbolic paraboloid f(x, y) = x^2 - y^2 -> K = -4 / (1 + 4x^2 + 4y^2)^2
    max_err_hyp = 0.0
    for _ in range(15):
        x, y = rng.uniform(-2.0, 2.0), rng.uniform(-2.0, 2.0)
        K_form = graph_K_formula(2 * x, -2 * y, 2.0, 0.0, -2.0)
        K_exact = -4.0 / ((1.0 + 4 * x * x + 4 * y * y) ** 2)
        K_num = gauss_curvature_from_param(lambda u, v: (u, v, u * u - v * v), x, y)
        max_err_hyp = max(max_err_hyp, abs(K_form - K_exact), abs(K_num - K_exact))
    assert max_err_hyp < 1e-8
    print(f"  Hyperbolic paraboloid z=x^2-y^2: max err = {max_err_hyp:.2e}")

    # 1c. Cylinder f(x, y) = sqrt(4 - x^2) -> K == 0
    max_err_cyl = 0.0
    for _ in range(10):
        x, y = rng.uniform(-1.5, 1.5), rng.uniform(-3.0, 3.0)
        s = math.sqrt(4.0 - x * x)
        K_form = graph_K_formula(-x / s, 0.0, -4.0 / (s ** 3), 0.0, 0.0)
        K_num = gauss_curvature_from_param(lambda u, v: (u, v, math.sqrt(4.0 - u * u)), x, y)
        max_err_cyl = max(max_err_cyl, abs(K_form), abs(K_num))
    assert max_err_cyl < 1e-9
    print(f"  Cylinder z=sqrt(4-x^2): max |K| = {max_err_cyl:.2e}")

    # 1d. General asymmetric smooth function + SO(3) rigid-motion invariance
    def f_gen(x, y):
        return math.sin(x) * math.cos(y) + 0.3 * x * x * y - 0.2 * y * y * y

    max_err_gen = 0.0
    max_err_rot = 0.0
    for _ in range(20):
        x, y = rng.uniform(-1.5, 1.5), rng.uniform(-1.5, 1.5)
        fx = math.cos(x) * math.cos(y) + 0.6 * x * y
        fy = -math.sin(x) * math.sin(y) + 0.3 * x * x - 0.6 * y * y
        fxx = -math.sin(x) * math.cos(y) + 0.6 * y
        fxy = -math.cos(x) * math.sin(y) + 0.6 * x
        fyy = -math.sin(x) * math.cos(y) - 1.2 * y
        K_form = graph_K_formula(fx, fy, fxx, fxy, fyy)
        K_num = gauss_curvature_from_param(lambda u, v: (u, v, f_gen(u, v)), x, y)
        Q = random_so3(rng)
        shift = (rng.uniform(-2, 2), rng.uniform(-2, 2), rng.uniform(-2, 2))
        K_rot = gauss_curvature_from_param(
            lambda u, v, Q=Q, shift=shift: vadd(matvec(Q, (u, v, f_gen(u, v))), shift),
            x,
            y,
        )
        max_err_gen = max(max_err_gen, abs(K_form - K_num))
        max_err_rot = max(max_err_rot, abs(K_form - K_rot))
    assert max_err_gen < 1e-8
    assert max_err_rot < 1e-8
    print(f"  General smooth graph: max |K_formula - K_num| = {max_err_gen:.2e}, SO(3) invariance err = {max_err_rot:.2e}")

    print("\n=== 2. Compact Surface Extremum Bounds (z-max >= 0 vs ||p||^2-max >= 1/R^2) ===")
    # 2a. Ellipsoid x^2/a^2 + y^2/b^2 + z^2/c^2 = 1 with a=2, b=3, c=4
    # Max of ||p||^2 is at (0, 0, 4) with R = 4; K(0, 0, c) = c^2 / (a^2 * b^2) = 16/36 = 4/9 >= 1/16
    a, b, c = 2.0, 3.0, 4.0
    f_ell = lambda x, y: c * math.sqrt(1.0 - (x * x) / (a * a) - (y * y) / (b * b))
    K_ell_top = gauss_curvature_from_param(lambda u, v: (u, v, f_ell(u, v)), 0.0, 0.0)
    K_ell_exact = (c * c) / (a * a * b * b)
    assert abs(K_ell_top - K_ell_exact) < 1e-9
    assert K_ell_top >= 1.0 / (c * c) - 1e-12
    print(f"  Ellipsoid (2,3,4) at ||p||-max (0,0,4): K = {K_ell_top:.6f} >= 1/R^2 = {1/(c*c):.6f}")

    # 2b. Quartic surface x^4 + y^4 + z^4 = 1
    # At z-max (0,0,1): z = (1 - x^4 - y^4)^(1/4) -> K = 0 (shows z-max only gives K >= 0!)
    # At ||p||^2-max p0 = (3^(-1/4), 3^(-1/4), 3^(-1/4)): R^2 = 3^(1/2), K > 1/R^2 = 1/sqrt(3)!
    f_q = lambda x, y: (1.0 - x ** 4 - y ** 4) ** 0.25
    K_q_top = gauss_curvature_from_param(lambda u, v: (u, v, f_q(u, v)), 0.0, 0.0, h=1e-3)
    assert abs(K_q_top) < 1e-6
    t0 = 3.0 ** (-0.25)
    R_q = math.sqrt(3.0 * t0 * t0)  # 3^(1/4)
    K_q_rmax = gauss_curvature_from_param(lambda u, v: (u, v, f_q(u, v)), t0, t0)
    # Exact K for F(x,y,z)=x^4+y^4+z^4-1 at (t0,t0,t0):
    # By symmetry, all principal curvatures equal kappa = 3 / (t0 * sqrt(3)) = 3^(3/4) -> wait:
    # Let's check: grad F = 4 t0^3 (1,1,1), ||grad F|| = 4*sqrt(3)*t0^3,
    # H_F = 12 t0^2 I_3, so for any unit tangent v perp (1,1,1),
    # kappa = (v^T H_F v) / ||grad F|| = 12 t0^2 / (4*sqrt(3)*t0^3) = sqrt(3)/t0 = 3^(3/4),
    # hence K = kappa^2 = 3^(3/2) = 3*sqrt(3) > 1/R_q^2 = 1/sqrt(3)!
    K_q_rmax_exact = 3.0 * math.sqrt(3.0)
    assert abs(K_q_rmax - K_q_rmax_exact) < 1e-6
    assert K_q_rmax >= 1.0 / (R_q * R_q)
    print(f"  Quartic x^4+y^4+z^4=1: at z-max (0,0,1), K = {K_q_top:.2e} (=0); at ||p||-max, K = {K_q_rmax:.6f} >= 1/R^2 = {1/(R_q*R_q):.6f}")

    print("\n=== 3. Torus of Revolution (R=2, r=1) Verification ===")
    R_tor, r_tor = 2.0, 1.0

    def torus_param(u, v):
        rad = R_tor + r_tor * math.cos(v)
        return (rad * math.cos(u), rad * math.sin(u), r_tor * math.sin(v))

    max_err_tor = 0.0
    max_grad_err = 0.0
    for iu in range(12):
        u = 2.0 * math.pi * iu / 12.0 + 0.13
        for iv in range(16):
            v = 2.0 * math.pi * iv / 16.0
            x, y, z = torus_param(u, v)
            rho = math.hypot(x, y)
            assert 1.0 - 1e-12 <= rho <= 3.0 + 1e-12
            assert abs(z) <= 1.0 + 1e-12
            # Implicit function F(x,y,z) = (sqrt(x^2+y^2) - 2)^2 + z^2 - 1
            F_val = (rho - 2.0) ** 2 + z * z - 1.0
            assert abs(F_val) < 1e-13
            gx = 2.0 * (rho - 2.0) * x / rho
            gy = 2.0 * (rho - 2.0) * y / rho
            gz = 2.0 * z
            grad_norm2 = gx * gx + gy * gy + gz * gz
            max_grad_err = max(max_grad_err, abs(grad_norm2 - 4.0))

            K_exact = math.cos(v) / (2.0 + math.cos(v))
            K_num = gauss_curvature_from_param(torus_param, u, v)
            max_err_tor = max(max_err_tor, abs(K_num - K_exact))
    assert max_grad_err < 1e-13
    assert max_err_tor < 1e-8
    print(f"  Torus regularity max |||grad F||^2 - 4| = {max_grad_err:.2e}")
    print(f"  Torus K(u,v) = cos(v)/(2+cos(v)) on 12x16 grid: max err = {max_err_tor:.2e}")

    # Cross-check outer equator (3,0,0) and inner equator (1,0,0) via Part 1 graph formula x = f(y, z)
    f_outer = lambda y, z: math.sqrt((2.0 + math.sqrt(1.0 - z * z)) ** 2 - y * y)
    f_inner = lambda y, z: math.sqrt((2.0 - math.sqrt(1.0 - z * z)) ** 2 - y * y)
    K_outer_graph = gauss_curvature_from_param(lambda y, z: (f_outer(y, z), y, z), 0.0, 0.0)
    K_inner_graph = gauss_curvature_from_param(lambda y, z: (f_inner(y, z), y, z), 0.0, 0.0)
    assert abs(K_outer_graph - 1.0 / 3.0) < 1e-9
    assert abs(K_inner_graph - (-1.0)) < 1e-9
    # Also check ||p||-max on torus is at outer equator with R=3 -> K = 1/3 >= 1/9 = 1/R^2
    assert K_outer_graph >= 1.0 / 9.0
    print(f"  Outer equator (3,0,0) via graph x=f(y,z): K = {K_outer_graph:.6f} (exact +1/3, >= 1/R^2 = 1/9)")
    print(f"  Inner equator (1,0,0) via graph x=f(y,z): K = {K_inner_graph:.6f} (exact -1)")

    # Numerical Gauss-Bonnet integral over T^2: int_0^{2pi} int_0^{2pi} K(u,v) * sqrt(EG-F^2) dv du == 0
    nv = 400
    dv = 2.0 * math.pi / nv
    gb_integral = 0.0
    for k in range(nv):
        v = (k + 0.5) * dv
        K_v = math.cos(v) / (2.0 + math.cos(v))
        dA_v = 2.0 * math.pi * (2.0 + math.cos(v)) * dv
        gb_integral += K_v * dA_v
    assert abs(gb_integral) < 1e-13
    print(f"  Gauss-Bonnet integral int_(T^2) K dA = {gb_integral:.2e} (exact 0)")

    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
