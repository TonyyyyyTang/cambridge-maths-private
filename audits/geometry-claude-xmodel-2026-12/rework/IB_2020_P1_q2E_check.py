#!/usr/bin/env python3
"""Independent verification for IB/2020/P1/q2E (Gauss map & curvature integral on a torus)."""

import math
import random
from decimal import Decimal, getcontext

getcontext().prec = 55


def dec_pi() -> Decimal:
    def atan_inv(n: int) -> Decimal:
        x = Decimal(1) / Decimal(n)
        x2 = x * x
        term = x
        total = term
        k = 1
        while True:
            term = -term * x2
            add = term / Decimal(2 * k + 1)
            if abs(add) < Decimal("1e-53"):
                break
            total += add
            k += 1
        return total

    return Decimal(4) * (Decimal(4) * atan_inv(5) - atan_inv(239))


PI = dec_pi()


def dec_sin_cos(x: Decimal):
    """High-precision (sin(x), cos(x)) via range reduction to [-pi, pi]."""
    two_pi = Decimal(2) * PI
    x = x - two_pi * ((x / two_pi).to_integral_value())
    # Taylor series
    x2 = x * x
    # sin
    term = x
    s = term
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k) * (2 * k + 1))
        if abs(term) < Decimal("1e-53"):
            break
        s += term
        k += 1
    # cos
    term = Decimal(1)
    c = term
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        if abs(term) < Decimal("1e-53"):
            break
        c += term
        k += 1
    return s, c


class Jet2:
    """2nd-order bivariate Taylor jet: f + fu*du + fv*dv + 0.5*fuu*du^2 + fuv*du*dv + 0.5*fvv*dv^2."""

    __slots__ = ("f", "fu", "fv", "fuu", "fuv", "fvv")

    def __init__(self, f, fu=Decimal(0), fv=Decimal(0), fuu=Decimal(0), fuv=Decimal(0), fvv=Decimal(0)):
        self.f = Decimal(f)
        self.fu = Decimal(fu)
        self.fv = Decimal(fv)
        self.fuu = Decimal(fuu)
        self.fuv = Decimal(fuv)
        self.fvv = Decimal(fvv)

    def __add__(self, other):
        if not isinstance(other, Jet2):
            other = Jet2(other)
        return Jet2(
            self.f + other.f,
            self.fu + other.fu,
            self.fv + other.fv,
            self.fuu + other.fuu,
            self.fuv + other.fuv,
            self.fvv + other.fvv,
        )

    def __radd__(self, other):
        return self.__add__(other)

    def __mul__(self, other):
        if not isinstance(other, Jet2):
            other = Jet2(other)
        return Jet2(
            self.f * other.f,
            self.fu * other.f + self.f * other.fu,
            self.fv * other.f + self.f * other.fv,
            self.fuu * other.f + Decimal(2) * self.fu * other.fu + self.f * other.fuu,
            self.fuv * other.f + self.fu * other.fv + self.fv * other.fu + self.f * other.fuv,
            self.fvv * other.f + Decimal(2) * self.fv * other.fv + self.f * other.fvv,
        )

    def __rmul__(self, other):
        return self.__mul__(other)


def jet_sin(j: Jet2) -> Jet2:
    s, c = dec_sin_cos(j.f)
    return Jet2(
        s,
        c * j.fu,
        c * j.fv,
        c * j.fuu - s * j.fu * j.fu,
        c * j.fuv - s * j.fu * j.fv,
        c * j.fvv - s * j.fv * j.fv,
    )


def jet_cos(j: Jet2) -> Jet2:
    s, c = dec_sin_cos(j.f)
    return Jet2(
        c,
        -s * j.fu,
        -s * j.fv,
        -s * j.fuu - c * j.fu * j.fu,
        -s * j.fuv - c * j.fu * j.fv,
        -s * j.fvv - c * j.fv * j.fv,
    )


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a):
    return dot(a, a).sqrt()


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def eval_torus_autodiff(u_val: Decimal, v_val: Decimal):
    """Evaluate sigma and its 1st & 2nd partial derivatives via 2nd-order autodiff."""
    u = Jet2(u_val, fu=Decimal(1))
    v = Jet2(v_val, fv=Decimal(1))
    r = Decimal(2) + jet_cos(v)
    x = r * jet_cos(u)
    y = r * jet_sin(u)
    z = jet_sin(v)
    sigma = (x.f, y.f, z.f)
    su = (x.fu, y.fu, z.fu)
    sv = (x.fv, y.fv, z.fv)
    suu = (x.fuu, y.fuu, z.fuu)
    suv = (x.fuv, y.fuv, z.fuv)
    svv = (x.fvv, y.fvv, z.fvv)
    return sigma, su, sv, suu, suv, svv


def eval_gauss_map_autodiff(u_val: Decimal, v_val: Decimal):
    """Evaluate f(sigma(u,v)) and its 1st partial derivatives via autodiff."""
    u = Jet2(u_val, fu=Decimal(1))
    v = Jet2(v_val, fv=Decimal(1))
    nx = jet_cos(u) * jet_cos(v)
    ny = jet_sin(u) * jet_cos(v)
    nz = jet_sin(v)
    f_val = (nx.f, ny.f, nz.f)
    fu = (nx.fu, ny.fu, nz.fu)
    fv = (nx.fv, ny.fv, nz.fv)
    return f_val, fu, fv


def test_differential_geometry_identities():
    """Check Gauss map, cross-section, rotational formula, Cartesian formula, FFF, SFF, K, and df."""
    rng = random.Random(20200102)
    sample_uv = [
        (Decimal(0), Decimal(0)),
        (Decimal(0), PI / Decimal(2)),
        (Decimal(0), PI),
        (Decimal(0), Decimal(3) * PI / Decimal(2)),
        (PI, Decimal(0)),
        (PI, PI / Decimal(3)),
        (PI, Decimal(5) * PI / Decimal(6)),
    ]
    for _ in range(30):
        sample_uv.append(
            (Decimal(str(rng.uniform(0, 6.2831853))), Decimal(str(rng.uniform(0, 6.2831853))))
        )

    max_n_err = Decimal(0)
    max_rot_err = Decimal(0)
    max_cart_err = Decimal(0)
    max_grad_err = Decimal(0)
    max_k_err = Decimal(0)
    max_df_err = Decimal(0)
    max_kda_err = Decimal(0)

    for u_val, v_val in sample_uv:
        sigma, su, sv, suu, suv, svv = eval_torus_autodiff(u_val, v_val)
        c_prod = cross(su, sv)
        c_norm = norm(c_prod)
        n_cross = (c_prod[0] / c_norm, c_prod[1] / c_norm, c_prod[2] / c_norm)

        su_val, cu_val = dec_sin_cos(u_val)
        sv_val, cv_val = dec_sin_cos(v_val)

        # 1. Explicit parametric formula
        n_formula = (cu_val * cv_val, su_val * cv_val, sv_val)
        max_n_err = max(max_n_err, norm(sub(n_cross, n_formula)))

        # 2. Rotation of y=0 cross-section C_+ normal (cos v, 0, sin v) by R_u
        n_cplus = (cv_val, Decimal(0), sv_val)
        n_rot = (cu_val * n_cplus[0] - su_val * n_cplus[1],
                 su_val * n_cplus[0] + cu_val * n_cplus[1],
                 n_cplus[2])
        max_rot_err = max(max_rot_err, norm(sub(n_cross, n_rot)))

        # 3. Cartesian formula on S
        x, y, z = sigma
        r = (x * x + y * y).sqrt()
        n_cart = ((Decimal(1) - Decimal(2) / r) * x, (Decimal(1) - Decimal(2) / r) * y, z)
        max_cart_err = max(max_cart_err, norm(sub(n_cross, n_cart)))

        # 4. Outward gradient of implicit torus g(x,y,z) = (sqrt(x^2+y^2) - 2)^2 + z^2 - 1
        g_val = (r - Decimal(2)) ** 2 + z * z - Decimal(1)
        assert abs(g_val) < Decimal("1e-50")
        grad_g = (Decimal(2) * (r - Decimal(2)) * x / r,
                  Decimal(2) * (r - Decimal(2)) * y / r,
                  Decimal(2) * z)
        ng = norm(grad_g)
        n_grad = (grad_g[0] / ng, grad_g[1] / ng, grad_g[2] / ng)
        max_grad_err = max(max_grad_err, norm(sub(n_cross, n_grad)))

        # 5. First & second fundamental forms and Gauss curvature K
        E = dot(su, su)
        F = dot(su, sv)
        G = dot(sv, sv)
        L = dot(suu, n_cross)
        M = dot(suv, n_cross)
        N = dot(svv, n_cross)

        assert abs(E - (Decimal(2) + cv_val) ** 2) < Decimal("1e-48")
        assert abs(F) < Decimal("1e-48")
        assert abs(G - Decimal(1)) < Decimal("1e-48")
        assert abs(L + (Decimal(2) + cv_val) * cv_val) < Decimal("1e-48")
        assert abs(M) < Decimal("1e-48")
        assert abs(N + Decimal(1)) < Decimal("1e-48")

        det1 = E * G - F * F
        det2 = L * N - M * M
        K_val = det2 / det1
        K_formula = cv_val / (Decimal(2) + cv_val)
        max_k_err = max(max_k_err, abs(K_val - K_formula))

        dA_factor = det1.sqrt()
        max_kda_err = max(max_kda_err, abs(K_val * dA_factor - cv_val))

        # 6. Independent check: det(df) = K by expanding f_u, f_v in tangent basis {su, sv}
        f_val, fu, fv = eval_gauss_map_autodiff(u_val, v_val)
        assert norm(sub(f_val, n_cross)) < Decimal("1e-48")
        # Since su . sv = 0, coordinates of a tangent vector w in {su, sv} are (w.su / E, w.sv / G)
        a11 = dot(fu, su) / E
        a21 = dot(fu, sv) / G
        a12 = dot(fv, su) / E
        a22 = dot(fv, sv) / G
        # Verify fu = a11*su + a21*sv and fv = a12*su + a22*sv (no normal component)
        assert abs(dot(fu, n_cross)) < Decimal("1e-48")
        assert abs(dot(fv, n_cross)) < Decimal("1e-48")
        det_df = a11 * a22 - a12 * a21
        max_df_err = max(max_df_err, abs(det_df - K_val))

    assert max_n_err < Decimal("1e-48")
    assert max_rot_err < Decimal("1e-48")
    assert max_cart_err < Decimal("1e-48")
    assert max_grad_err < Decimal("1e-48")
    assert max_k_err < Decimal("1e-48")
    assert max_df_err < Decimal("1e-48")
    assert max_kda_err < Decimal("1e-48")

    print(f"[PASS] Outward normal via sigma_u x sigma_v matches parametric formula: max_err = {max_n_err:.2e}")
    print(f"[PASS] Rotational symmetry formula R_u f(sigma(0,v)) matches: max_err = {max_rot_err:.2e}")
    print(f"[PASS] Cartesian formula ((1-2/r)x, (1-2/r)y, z) matches: max_err = {max_cart_err:.2e}")
    print(f"[PASS] Outward gradient nabla g / |nabla g| matches: max_err = {max_grad_err:.2e}")
    print(f"[PASS] Gauss curvature K = cos(v)/(2+cos(v)) matches FFF/SFF: max_err = {max_k_err:.2e}")
    print(f"[PASS] Jacobian det(df) = K matches: max_err = {max_df_err:.2e}")
    print(f"[PASS] Integrand K * sqrt(EG-F^2) = cos(v) matches: max_err = {max_kda_err:.2e}")


def test_y0_cross_section_and_double_cover():
    """Verify {y=0} cross-section circles and 2-to-1 signed covering of upper hemisphere U."""
    # Check C_+ (u=0) and C_- (u=pi)
    for k in range(12):
        v = Decimal(k) * PI / Decimal(6)
        sv, cv = dec_sin_cos(v)
        p_plus, su_p, sv_p, *_ = eval_torus_autodiff(Decimal(0), v)
        p_minus, su_m, sv_m, *_ = eval_torus_autodiff(PI, v)
        assert abs(p_plus[1]) < Decimal("1e-50")
        assert abs((p_plus[0] - Decimal(2)) ** 2 + p_plus[2] ** 2 - Decimal(1)) < Decimal("1e-50")
        assert abs(p_minus[1]) < Decimal("1e-50")
        assert abs((p_minus[0] + Decimal(2)) ** 2 + p_minus[2] ** 2 - Decimal(1)) < Decimal("1e-50")
        # Radial vectors from centres (2,0,0) and (-2,0,0)
        n_p = (p_plus[0] - Decimal(2), p_plus[1], p_plus[2])
        n_m = (p_minus[0] + Decimal(2), p_minus[1], p_minus[2])
        assert abs(dot(n_p, su_p)) < Decimal("1e-50") and abs(dot(n_p, sv_p)) < Decimal("1e-50")
        assert abs(dot(n_m, su_m)) < Decimal("1e-50") and abs(dot(n_m, sv_m)) < Decimal("1e-50")
        assert norm(sub(n_p, (cv, Decimal(0), sv))) < Decimal("1e-50")
        assert norm(sub(n_m, (-cv, Decimal(0), sv))) < Decimal("1e-50")
    print("[PASS] {y=0} cross-section C_+ and C_- radial outward normals verified")

    # Verify double-covering of U \ {N} by A_+ (v in (0, pi/2), K > 0) and A_- (v in (pi/2, pi), K < 0)
    rng = random.Random(2020)
    for _ in range(20):
        # Random point on U \ {N}: longitude phi in [0, 2pi), latitude psi in (0, pi/2)
        lon = rng.uniform(0.01, 2 * math.pi - 0.01)
        lat = rng.uniform(0.05, math.pi / 2 - 0.05)
        q = (math.cos(lon) * math.cos(lat), math.sin(lon) * math.cos(lat), math.sin(lat))
        # Preimage 1 in A_+: u = lon, v = lat
        u1, v1 = lon, lat
        f1 = (math.cos(u1) * math.cos(v1), math.sin(u1) * math.cos(v1), math.sin(v1))
        k1 = math.cos(v1) / (2.0 + math.cos(v1))
        # Preimage 2 in A_-: u = (lon + pi) mod 2pi, v = pi - lat
        u2, v2 = (lon + math.pi) % (2 * math.pi), math.pi - lat
        f2 = (math.cos(u2) * math.cos(v2), math.sin(u2) * math.cos(v2), math.sin(v2))
        k2 = math.cos(v2) / (2.0 + math.cos(v2))
        assert math.dist(f1, q) < 1e-15 and k1 > 0
        assert math.dist(f2, q) < 1e-15 and k2 < 0
    print("[PASS] Double-cover of U \\ {N} verified: A_+ has K > 0 (+1 sheet), A_- has K < 0 (-1 sheet)")


def test_numerical_quadrature():
    """Numerically integrate K * dA directly from FFF/SFF (without simplifying K*dA -> cos v)."""
    # Raw float evaluator from sigma_u, sigma_v, sigma_uu, sigma_uv, sigma_vv
    def raw_k_da(u: float, v: float) -> float:
        cv, sv = math.cos(v), math.sin(v)
        cu, su = math.cos(u), math.sin(u)
        r = 2.0 + cv
        sig_u = (-r * su, r * cu, 0.0)
        sig_v = (-sv * cu, -sv * su, cv)
        sig_uu = (-r * cu, -r * su, 0.0)
        sig_uv = (sv * su, -sv * cu, 0.0)
        sig_vv = (-cv * cu, -cv * su, -sv)
        cx = sig_u[1] * sig_v[2] - sig_u[2] * sig_v[1]
        cy = sig_u[2] * sig_v[0] - sig_u[0] * sig_v[2]
        cz = sig_u[0] * sig_v[1] - sig_u[1] * sig_v[0]
        cn = math.sqrt(cx * cx + cy * cy + cz * cz)
        n = (cx / cn, cy / cn, cz / cn)
        E = sum(a * b for a, b in zip(sig_u, sig_u))
        F = sum(a * b for a, b in zip(sig_u, sig_v))
        G = sum(a * b for a, b in zip(sig_v, sig_v))
        L = sum(a * b for a, b in zip(sig_uu, n))
        M = sum(a * b for a, b in zip(sig_uv, n))
        N = sum(a * b for a, b in zip(sig_vv, n))
        det1 = E * G - F * F
        K = (L * N - M * M) / det1
        return K * math.sqrt(det1)

    def simpson_2d(func, u0, u1, v0, v1, nu=120, nv=800):
        hu = (u1 - u0) / nu
        hv = (v1 - v0) / nv
        total = 0.0
        for i in range(nu + 1):
            wu = 1.0 if (i == 0 or i == nu) else (4.0 if i % 2 == 1 else 2.0)
            u = u0 + i * hu
            for j in range(nv + 1):
                wv = 1.0 if (j == 0 or j == nv) else (4.0 if j % 2 == 1 else 2.0)
                v = v0 + j * hv
                total += wu * wv * func(u, v)
        return total * (hu / 3.0) * (hv / 3.0)

    i_outer_upper = simpson_2d(raw_k_da, 0.0, 2 * math.pi, 0.0, math.pi / 2)
    i_inner_upper = simpson_2d(raw_k_da, 0.0, 2 * math.pi, math.pi / 2, math.pi)
    i_f_inv_U = simpson_2d(raw_k_da, 0.0, 2 * math.pi, 0.0, math.pi)
    i_negf_inv_U = simpson_2d(raw_k_da, 0.0, 2 * math.pi, math.pi, 2 * math.pi)
    i_total = simpson_2d(raw_k_da, 0.0, 2 * math.pi, 0.0, 2 * math.pi)

    assert abs(i_outer_upper - 2 * math.pi) < 1e-11
    assert abs(i_inner_upper + 2 * math.pi) < 1e-11
    assert abs(i_f_inv_U) < 1e-13
    assert abs(i_negf_inv_U) < 1e-13
    assert abs(i_total) < 1e-13

    print(f"[PASS] Quadrature on A_+ (outer upper):    {i_outer_upper:+.15f} (expected +2*pi = {2*math.pi:+.15f}, err = {abs(i_outer_upper - 2*math.pi):.2e})")
    print(f"[PASS] Quadrature on A_- (inner upper):    {i_inner_upper:+.15f} (expected -2*pi = {-2*math.pi:+.15f}, err = {abs(i_inner_upper + 2*math.pi):.2e})")
    print(f"[PASS] Quadrature on f^(-1)(U) (outward):  {i_f_inv_U:+.15e} (expected 0)")
    print(f"[PASS] Quadrature on (-f)^(-1)(U) (inward):{i_negf_inv_U:+.15e} (expected 0)")
    print(f"[PASS] Quadrature on full torus S:         {i_total:+.15e} (expected 0 = 2*pi*chi(S))")


if __name__ == "__main__":
    test_differential_geometry_identities()
    test_y0_cross_section_and_double_cover()
    test_numerical_quadrature()
    print("ALL CHECKS PASSED for IB/2020/P1/q2E.")
