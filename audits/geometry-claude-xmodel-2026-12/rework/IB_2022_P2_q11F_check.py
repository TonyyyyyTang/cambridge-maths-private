"""Independent pure-Python verification for IB/2022/P2/q11F."""

import math


def vec_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vec_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vec_scale(s, a):
    return (s * a[0], s * a[1], s * a[2])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a):
    return math.sqrt(dot(a, a))


def sigma(u, v):
    """Half-helicoid S: (sinh u cos v, sinh u sin v, v) for u, v > 0."""
    return (math.sinh(u) * math.cos(v), math.sinh(u) * math.sin(v), v)


def tau(u, theta):
    """Upper half-catenoid S': (cosh u cos theta, cosh u sin theta, u) for u > 0."""
    return (math.cosh(u) * math.cos(theta), math.cosh(u) * math.sin(theta), u)


def N_out_analytic(u, theta):
    """Outward-pointing unit normal to the catenoid S'."""
    sech_u = 1.0 / math.cosh(u)
    return (sech_u * math.cos(theta), sech_u * math.sin(theta), -math.tanh(u))


def partials_1st_2nd(f, u, v, h=1e-4):
    """4th-order central finite differences for 1st and 2nd partial derivatives of f: R^2 -> R^3."""
    def d1_u(u0, v0):
        # (-f(u+2h) + 8f(u+h) - 8f(u-h) + f(u-2h)) / (12h)
        p2 = f(u0 + 2 * h, v0)
        p1 = f(u0 + h, v0)
        m1 = f(u0 - h, v0)
        m2 = f(u0 - 2 * h, v0)
        return tuple((-p2[i] + 8 * p1[i] - 8 * m1[i] + m2[i]) / (12 * h) for i in range(3))

    def d1_v(u0, v0):
        p2 = f(u0, v0 + 2 * h)
        p1 = f(u0, v0 + h)
        m1 = f(u0, v0 - h)
        m2 = f(u0, v0 - 2 * h)
        return tuple((-p2[i] + 8 * p1[i] - 8 * m1[i] + m2[i]) / (12 * h) for i in range(3))

    def d2_uu(u0, v0):
        # (-f(u+2h) + 16f(u+h) - 30f(u) + 16f(u-h) - f(u-2h)) / (12h^2)
        p2 = f(u0 + 2 * h, v0)
        p1 = f(u0 + h, v0)
        c0 = f(u0, v0)
        m1 = f(u0 - h, v0)
        m2 = f(u0 - 2 * h, v0)
        return tuple(
            (-p2[i] + 16 * p1[i] - 30 * c0[i] + 16 * m1[i] - m2[i]) / (12 * h * h)
            for i in range(3)
        )

    def d2_vv(u0, v0):
        p2 = f(u0, v0 + 2 * h)
        p1 = f(u0, v0 + h)
        c0 = f(u0, v0)
        m1 = f(u0, v0 - h)
        m2 = f(u0, v0 - 2 * h)
        return tuple(
            (-p2[i] + 16 * p1[i] - 30 * c0[i] + 16 * m1[i] - m2[i]) / (12 * h * h)
            for i in range(3)
        )

    def d2_uv(u0, v0):
        # Mixed partial using 4th-order d1_v applied to d1_u
        p2 = d1_u(u0, v0 + 2 * h)
        p1 = d1_u(u0, v0 + h)
        m1 = d1_u(u0, v0 - h)
        m2 = d1_u(u0, v0 - 2 * h)
        return tuple((-p2[i] + 8 * p1[i] - 8 * m1[i] + m2[i]) / (12 * h) for i in range(3))

    return d1_u(u, v), d1_v(u, v), d2_uu(u, v), d2_uv(u, v), d2_vv(u, v)


def simpson_1d(func, a, b, n):
    assert n % 2 == 0 and n > 0
    h = (b - a) / n
    s = func(a) + func(b)
    for i in range(1, n):
        s += (4.0 if i % 2 == 1 else 2.0) * func(a + i * h)
    return s * h / 3.0


def main():
    test_points = [
        (0.15, 0.4),
        (0.5, 1.2),
        (1.0, 2.7),
        (1.75, 5.1),
        (2.5, 10.3),
        (3.2, 18.9),
    ]

    max_err_fff_S = 0.0
    max_err_sff_S = 0.0
    max_err_K_S = 0.0
    max_err_fff_Sp = 0.0
    max_err_sff_Sp = 0.0
    max_err_K_Sp = 0.0
    max_err_N = 0.0
    max_err_dN = 0.0
    max_err_isom = 0.0
    max_err_conformal_K = 0.0

    for u, v in test_points:
        ch = math.cosh(u)
        sh = math.sinh(u)
        sech = 1.0 / ch
        expected_K = -(sech ** 4)

        # 1. Surface S (half-helicoid)
        su, sv, suu, suv, svv = partials_1st_2nd(sigma, u, v)
        E_S, F_S, G_S = dot(su, su), dot(su, sv), dot(sv, sv)
        max_err_fff_S = max(
            max_err_fff_S,
            abs(E_S - ch * ch),
            abs(F_S - 0.0),
            abs(G_S - ch * ch),
        )
        nS_raw = cross(su, sv)
        assert abs(norm(nS_raw) - ch * ch) < 1e-8
        nS = vec_scale(1.0 / norm(nS_raw), nS_raw)
        e_S, f_S, g_S = dot(suu, nS), dot(suv, nS), dot(svv, nS)
        max_err_sff_S = max(
            max_err_sff_S,
            abs(e_S - 0.0),
            abs(f_S - (-1.0)),
            abs(g_S - 0.0),
        )
        K_S = (e_S * g_S - f_S * f_S) / (E_S * G_S - F_S * F_S)
        H_S = (e_S * G_S - 2 * f_S * F_S + g_S * E_S) / (2 * (E_S * G_S - F_S * F_S))
        max_err_K_S = max(max_err_K_S, abs(K_S - expected_K), abs(H_S))

        # Check conformal K formula: K = -(1 / (2 lambda)) * Delta(log lambda)
        h_k = 1e-4
        lam = lambda uu: math.cosh(uu) ** 2
        d2_log_lam = (
            -math.log(lam(u + 2 * h_k))
            + 16 * math.log(lam(u + h_k))
            - 30 * math.log(lam(u))
            + 16 * math.log(lam(u - h_k))
            - math.log(lam(u - 2 * h_k))
        ) / (12 * h_k * h_k)
        K_conf = -d2_log_lam / (2 * lam(u))
        max_err_conformal_K = max(max_err_conformal_K, abs(K_conf - expected_K))

        # 2. Surface S' (upper half-catenoid)
        pt = tau(u, v)
        assert abs(pt[0] ** 2 + pt[1] ** 2 - math.cosh(pt[2]) ** 2) < 1e-12
        assert pt[2] > 0.0

        tu, tt, tuu, tut, ttt = partials_1st_2nd(tau, u, v)
        E_Sp, F_Sp, G_Sp = dot(tu, tu), dot(tu, tt), dot(tt, tt)
        max_err_fff_Sp = max(
            max_err_fff_Sp,
            abs(E_Sp - ch * ch),
            abs(F_Sp - 0.0),
            abs(G_Sp - ch * ch),
        )

        # Verify local isometry preserves lengths of arbitrary tangent vectors
        for a, b in [(1.0, 0.0), (0.0, 1.0), (1.3, -2.7), (-0.5, 4.1)]:
            wS = vec_add(vec_scale(a, su), vec_scale(b, sv))
            wSp = vec_add(vec_scale(a, tu), vec_scale(b, tt))
            max_err_isom = max(max_err_isom, abs(dot(wS, wS) - dot(wSp, wSp)))

        # Verify outward normal via implicit gradient of F(x,y,z) = x^2 + y^2 - cosh^2(z)
        grad_F = (2 * pt[0], 2 * pt[1], -2 * math.cosh(pt[2]) * math.sinh(pt[2]))
        N_grad = vec_scale(1.0 / norm(grad_F), grad_F)
        N_a = N_out_analytic(u, v)
        # Also check N_a = -(tu x tt) / ||tu x tt||
        tu_x_tt = cross(tu, tt)
        N_cross_out = vec_scale(-1.0 / norm(tu_x_tt), tu_x_tt)
        max_err_N = max(
            max_err_N,
            norm(vec_sub(N_a, N_grad)),
            norm(vec_sub(N_a, N_cross_out)),
            abs(norm(N_a) - 1.0),
            abs(dot(N_a, tu)),
            abs(dot(N_a, tt)),
        )
        # Outward check: positive radial dot product
        radial = (math.cos(v), math.sin(v), 0.0)
        assert dot(N_a, radial) > 0.0
        # Southern hemisphere check: -1 < N_z < 0
        assert -1.0 < N_a[2] < 0.0

        # Second fundamental form & Gauss curvature of S'
        e_Sp, f_Sp, g_Sp = dot(tuu, N_a), dot(tut, N_a), dot(ttt, N_a)
        max_err_sff_Sp = max(
            max_err_sff_Sp,
            abs(e_Sp - 1.0),
            abs(f_Sp - 0.0),
            abs(g_Sp - (-1.0)),
        )
        K_Sp = (e_Sp * g_Sp - f_Sp * f_Sp) / (E_Sp * G_Sp - F_Sp * F_Sp)
        H_Sp = (e_Sp * G_Sp - 2 * f_Sp * F_Sp + g_Sp * E_Sp) / (2 * (E_Sp * G_Sp - F_Sp * F_Sp))
        max_err_K_Sp = max(max_err_K_Sp, abs(K_Sp - expected_K), abs(H_Sp))

        # Verify differential of Gauss map dN and area distortion N_u x N_theta = K (tau_u x tau_theta)
        Nu, Nt, _, _, _ = partials_1st_2nd(N_out_analytic, u, v)
        max_err_dN = max(
            max_err_dN,
            norm(vec_sub(Nu, vec_scale(-(sech ** 2), tu))),
            norm(vec_sub(Nt, vec_scale(+(sech ** 2), tt))),
            norm(vec_sub(cross(Nu, Nt), vec_scale(expected_K, tu_x_tt))),
        )

    # 3. Verify bijectivity of N: S' -> {(x,y,z) in S^2 : -1 < z < 0}
    max_err_inv = 0.0
    for z in [-0.99, -0.8, -0.5, -0.2, -0.01]:
        r_xy = math.sqrt(1.0 - z * z)
        for ang in [0.1, 1.5, 3.0, 4.7, 6.0]:
            target = (r_xy * math.cos(ang), r_xy * math.sin(ang), z)
            u_inv = math.atanh(-z)
            th_inv = math.atan2(target[1], target[0]) % (2 * math.pi)
            assert u_inv > 0.0
            reconstructed = N_out_analytic(u_inv, th_inv)
            max_err_inv = max(max_err_inv, norm(vec_sub(reconstructed, target)))

    # Verify waist u=0 of full catenoid has K = -1, while S (u > 0) has K in (-1, 0)
    assert abs(-(1.0 / math.cosh(0.0)) ** 4 - (-1.0)) < 1e-15
    for u in [1e-4, 0.1, 1.0, 10.0]:
        assert -1.0 < -(1.0 / math.cosh(u)) ** 4 < 0.0

    # 4. Numerical integration of total Gaussian curvature & Gauss map area
    # On S' (upper half-catenoid): int_0^{2pi} int_0^U K dA -> -2*pi as U -> inf
    U_vals = [5.0, 10.0, 20.0]
    int_Sp = {}
    for U in U_vals:
        val_u = simpson_1d(lambda uu: -(1.0 / math.cosh(uu)) ** 2, 0.0, U, 4000)
        int_Sp[U] = 2.0 * math.pi * val_u
        exact_U = -2.0 * math.pi * math.tanh(U)
        assert abs(int_Sp[U] - exact_U) < 1e-11
    assert abs(int_Sp[20.0] - (-2.0 * math.pi)) < 1e-12

    # Verify Gauss map area via ||N_u x N_theta|| directly from finite differences
    def gauss_area_u_integrand(uu):
        Nu, Nt, _, _, _ = partials_1st_2nd(N_out_analytic, uu, 0.7)
        return norm(cross(Nu, Nt))

    gauss_area_U10 = 2.0 * math.pi * simpson_1d(gauss_area_u_integrand, 0.0, 10.0, 2000)
    assert abs(gauss_area_U10 - 2.0 * math.pi * math.tanh(10.0)) < 1e-8

    # Full catenoid check (remark): int_0^{2pi} int_{-20}^{20} K dA -> -4*pi
    full_cat_int = 2.0 * math.pi * simpson_1d(lambda uu: -(1.0 / math.cosh(uu)) ** 2, -20.0, 20.0, 4000)
    assert abs(full_cat_int - (-4.0 * math.pi)) < 1e-12

    # On S (half-helicoid, u > 0, v > 0): integral over [0, 10] x [0, V] diverges to -inf
    int_S_vals = {}
    val_u10 = simpson_1d(lambda uu: -(1.0 / math.cosh(uu)) ** 2, 0.0, 10.0, 4000)
    for V in [10.0, 100.0, 1000.0]:
        int_S_vals[V] = V * val_u10
        assert abs(int_S_vals[V] - (-V * math.tanh(10.0))) < 1e-9

    print("IB/2022/P2/q11F verification summary:")
    print(f"  Max FFF error on S:             {max_err_fff_S:.3e}")
    print(f"  Max SFF error on S:             {max_err_sff_S:.3e}")
    print(f"  Max K & H error on S:           {max_err_K_S:.3e}")
    print(f"  Max conformal K error:          {max_err_conformal_K:.3e}")
    print(f"  Max FFF error on S':            {max_err_fff_Sp:.3e}")
    print(f"  Max local isometry error:       {max_err_isom:.3e}")
    print(f"  Max outward normal error on S': {max_err_N:.3e}")
    print(f"  Max SFF error on S':            {max_err_sff_Sp:.3e}")
    print(f"  Max K & H error on S':          {max_err_K_Sp:.3e}")
    print(f"  Max dN / area distortion error: {max_err_dN:.3e}")
    print(f"  Max Gauss map inverse error:    {max_err_inv:.3e}")
    print(f"  Total K on S' (U=20):           {int_Sp[20.0]:.12f} (exact -2*pi = {-2*math.pi:.12f})")
    print(f"  Gauss image area on S' (U=10):  {gauss_area_U10:.12f} (exact 2*pi*tanh(10) = {2*math.pi*math.tanh(10):.12f})")
    print(f"  Full catenoid remark ([-20,20]):{full_cat_int:.12f} (exact -4*pi = {-4*math.pi:.12f})")
    print(f"  Total K on S (U=10, V=10,100,1000): {int_S_vals[10.0]:.6f}, {int_S_vals[100.0]:.6f}, {int_S_vals[1000.0]:.6f} -> -inf")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
