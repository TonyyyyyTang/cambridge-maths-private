#!/usr/bin/env python3
"""Independent pure-stdlib verification for IB/2015/P2/q14F."""

from decimal import Decimal, getcontext

getcontext().prec = 60


class Jet2:
    """Exact 2nd-order bivariate Taylor jet f + f_u du + f_v dv + 1/2 f_uu du^2 + f_uv du dv + 1/2 f_vv dv^2."""

    __slots__ = ("val", "du", "dv", "duu", "duv", "dvv")

    def __init__(self, val, du=0, dv=0, duu=0, duv=0, dvv=0):
        self.val = Decimal(val)
        self.du = Decimal(du)
        self.dv = Decimal(dv)
        self.duu = Decimal(duu)
        self.duv = Decimal(duv)
        self.dvv = Decimal(dvv)

    def __add__(self, other):
        if not isinstance(other, Jet2):
            other = Jet2(other)
        return Jet2(
            self.val + other.val,
            self.du + other.du,
            self.dv + other.dv,
            self.duu + other.duu,
            self.duv + other.duv,
            self.dvv + other.dvv,
        )

    def __sub__(self, other):
        if not isinstance(other, Jet2):
            other = Jet2(other)
        return Jet2(
            self.val - other.val,
            self.du - other.du,
            self.dv - other.dv,
            self.duu - other.duu,
            self.duv - other.duv,
            self.dvv - other.dvv,
        )

    def __mul__(self, other):
        if not isinstance(other, Jet2):
            other = Jet2(other)
        return Jet2(
            self.val * other.val,
            self.val * other.du + self.du * other.val,
            self.val * other.dv + self.dv * other.val,
            self.val * other.duu + Decimal(2) * self.du * other.du + self.duu * other.val,
            self.val * other.duv + self.du * other.dv + self.dv * other.du + self.duv * other.val,
            self.val * other.dvv + Decimal(2) * self.dv * other.dv + self.dvv * other.val,
        )

    def __rmul__(self, other):
        return Jet2(other) * self

    def __radd__(self, other):
        return Jet2(other) + self


def det3_dec(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def det4_dec(M):
    """Exact 4x4 determinant via cofactor expansion along row 0."""
    total = Decimal(0)
    for col in range(4):
        minor = [[M[r][c] for c in range(4) if c != col] for r in range(1, 4)]
        sign = Decimal(1) if col % 2 == 0 else Decimal(-1)
        total += sign * M[0][col] * det3_dec(minor)
    return total


def test_part_a_geometry():
    """Sanity checks for S1, S2, S3."""
    # S1: distance from (2,3,0) to line (t, t, 3) is minimized at t = 5/2, d^2 = 9.5 > 9
    t_min = Decimal("2.5")
    d2_min = (t_min - 2) ** 2 + (t_min - 3) ** 2 + Decimal(3) ** 2
    assert d2_min == Decimal("9.5") and d2_min > Decimal(9)

    # S2: x^2 + y^2 - z^2 = 1 => x^2 + y^2 = 1 + z^2 >= 1 => |grad F|^2 = 4(x^2+y^2+z^2) >= 4
    for z in [Decimal("-5"), Decimal("0"), Decimal("2.3")]:
        # Sample point (sqrt(1+z^2), 0, z)
        x = (Decimal(1) + z * z).sqrt()
        y = Decimal(0)
        grad_sq = Decimal(4) * (x * x + y * y + z * z)
        assert grad_sq >= Decimal(4)

    # S3: for any eps > 0, P_pm = (eps/2, 0, +-eps/2) satisfy x^2+y^2-z^2=0 and ||P_pm|| < eps
    eps = Decimal("0.01")
    for sgn in (Decimal(1), Decimal(-1)):
        x, y, z = eps / 2, Decimal(0), sgn * eps / 2
        assert x * x + y * y - z * z == Decimal(0)
        assert x * x + y * y + z * z < eps * eps

    print("[PASS] Part (a) S1, S2, S3 geometric checks OK")


def test_part_b_fundamental_forms_and_curvature():
    """Verify I, II, K via 3 independent methods in 60-digit Decimal:
    1) Exact 2nd-order jets of f(u,v) = (u^2, u*v, v), plus Weingarten -f_i . n_j check;
    2) Implicit surface F(x,y,z) = y^2 - x*z^2 = 0 bordered Hessian formula;
    3) Intrinsic Brioschi formula (Theorema Egregium) from E, F, G and their derivatives alone.
    """
    test_points = [
        (Decimal("0"), Decimal("1")),
        (Decimal("0"), Decimal("0.25")),
        (Decimal("1"), Decimal("1")),
        (Decimal("-1.5"), Decimal("2.25")),
        (Decimal("0.37"), Decimal("0.11")),
        (Decimal("3.2"), Decimal("5.7")),
        (Decimal("-0.8"), Decimal("0.05")),
    ]

    max_err_I = Decimal(0)
    max_err_II = Decimal(0)
    max_err_weingarten = Decimal(0)
    max_err_K_param = Decimal(0)
    max_err_K_implicit = Decimal(0)
    max_err_K_brioschi = Decimal(0)

    def unit_normal_dec(u, v):
        D = (Decimal(4) * u ** 4 + Decimal(4) * u ** 2 + v ** 2).sqrt()
        return (v / D, Decimal(-2) * u / D, Decimal(2) * u * u / D)

    h = Decimal("1e-18")

    for u, v in test_points:
        # Bijectivity check: f^{-1}(x, y, z) = (y/z, z)
        x_val, y_val, z_val = u * u, u * v, v
        assert abs(y_val / z_val - u) < Decimal("1e-55")
        assert z_val == v
        assert abs(y_val * y_val - x_val * z_val * z_val) < Decimal("1e-55")

        # --- Method 1: Exact 2nd-order jet of f(u, v) ---
        U = Jet2(u, du=1)
        V = Jet2(v, dv=1)
        X = U * U
        Y = U * V
        Z = V

        fu = (X.du, Y.du, Z.du)
        fv = (X.dv, Y.dv, Z.dv)
        fuu = (X.duu, Y.duu, Z.duu)
        fuv = (X.duv, Y.duv, Z.duv)
        fvv = (X.dvv, Y.dvv, Z.dvv)

        E = sum(a * a for a in fu)
        F = sum(a * b for a, b in zip(fu, fv))
        G = sum(a * a for a in fv)

        E_closed = Decimal(4) * u * u + v * v
        F_closed = u * v
        G_closed = u * u + Decimal(1)
        W2_closed = Decimal(4) * u ** 4 + Decimal(4) * u ** 2 + v ** 2
        max_err_I = max(
            max_err_I,
            abs(E - E_closed),
            abs(F - F_closed),
            abs(G - G_closed),
            abs(E * G - F * F - W2_closed),
        )

        # Cross product fu x fv
        cp = (
            fu[1] * fv[2] - fu[2] * fv[1],
            fu[2] * fv[0] - fu[0] * fv[2],
            fu[0] * fv[1] - fu[1] * fv[0],
        )
        cp_norm = (cp[0] ** 2 + cp[1] ** 2 + cp[2] ** 2).sqrt()
        n = tuple(c / cp_norm for c in cp)
        assert abs(sum(a * b for a, b in zip(n, fu))) < Decimal("1e-55")
        assert abs(sum(a * b for a, b in zip(n, fv))) < Decimal("1e-55")
        assert abs(sum(a * a for a in n) - Decimal(1)) < Decimal("1e-55")

        L = sum(a * b for a, b in zip(fuu, n))
        M = sum(a * b for a, b in zip(fuv, n))
        N = sum(a * b for a, b in zip(fvv, n))

        W = W2_closed.sqrt()
        L_closed = Decimal(2) * v / W
        M_closed = Decimal(-2) * u / W
        N_closed = Decimal(0)
        max_err_II = max(
            max_err_II,
            abs(L - L_closed),
            abs(M - M_closed),
            abs(N - N_closed),
        )

        # Cross-check Weingarten formulas: L = -fu . n_u, M = -fu . n_v = -fv . n_u, N = -fv . n_v
        nu = tuple((a - b) / (Decimal(2) * h) for a, b in zip(unit_normal_dec(u + h, v), unit_normal_dec(u - h, v)))
        nv = tuple((a - b) / (Decimal(2) * h) for a, b in zip(unit_normal_dec(u, v + h), unit_normal_dec(u, v - h)))
        L_w = -sum(a * b for a, b in zip(fu, nu))
        M_w1 = -sum(a * b for a, b in zip(fu, nv))
        M_w2 = -sum(a * b for a, b in zip(fv, nu))
        N_w = -sum(a * b for a, b in zip(fv, nv))
        max_err_weingarten = max(
            max_err_weingarten,
            abs(L - L_w),
            abs(M - M_w1),
            abs(M - M_w2),
            abs(N - N_w),
        )

        K_param = (L * N - M * M) / (E * G - F * F)
        K_closed = Decimal(-4) * u * u / (W2_closed * W2_closed)
        max_err_K_param = max(max_err_K_param, abs(K_param - K_closed))

        # --- Method 2: Implicit surface F(x,y,z) = y^2 - x*z^2 = 0 bordered Hessian ---
        gx, gy, gz = -z_val * z_val, Decimal(2) * y_val, Decimal(-2) * x_val * z_val
        B = [
            [Decimal(0), Decimal(0), Decimal(-2) * z_val, gx],
            [Decimal(0), Decimal(2), Decimal(0), gy],
            [Decimal(-2) * z_val, Decimal(0), Decimal(-2) * x_val, gz],
            [gx, gy, gz, Decimal(0)],
        ]
        grad_norm_sq = gx * gx + gy * gy + gz * gz
        K_implicit = -det4_dec(B) / (grad_norm_sq * grad_norm_sq)
        max_err_K_implicit = max(max_err_K_implicit, abs(K_implicit - K_closed))

        # --- Method 3: Intrinsic Brioschi formula from E, F, G jets ---
        E_j = Decimal(4) * (U * U) + (V * V)
        F_j = U * V
        G_j = (U * U) + Decimal(1)
        m1 = [
            [-Decimal("0.5") * E_j.dvv + F_j.duv - Decimal("0.5") * G_j.duu, Decimal("0.5") * E_j.du, F_j.du - Decimal("0.5") * E_j.dv],
            [F_j.dv - Decimal("0.5") * G_j.du, E_j.val, F_j.val],
            [Decimal("0.5") * G_j.dv, F_j.val, G_j.val],
        ]
        m2 = [
            [Decimal(0), Decimal("0.5") * E_j.dv, Decimal("0.5") * G_j.du],
            [Decimal("0.5") * E_j.dv, E_j.val, F_j.val],
            [Decimal("0.5") * G_j.du, F_j.val, G_j.val],
        ]
        denom_eg = E_j.val * G_j.val - F_j.val * F_j.val
        K_brioschi = (det3_dec(m1) - det3_dec(m2)) / (denom_eg * denom_eg)
        max_err_K_brioschi = max(max_err_K_brioschi, abs(K_brioschi - K_closed))

        # Also check Cartesian expression K = -4x / (4x^2 + 4x + z^2)^2
        K_cart = Decimal(-4) * x_val / (Decimal(4) * x_val * x_val + Decimal(4) * x_val + z_val * z_val) ** 2
        assert abs(K_cart - K_closed) < Decimal("1e-55")

    assert max_err_I < Decimal("1e-55"), max_err_I
    assert max_err_II < Decimal("1e-55"), max_err_II
    assert max_err_weingarten < Decimal("1e-32"), max_err_weingarten
    assert max_err_K_param < Decimal("1e-55"), max_err_K_param
    assert max_err_K_implicit < Decimal("1e-55"), max_err_K_implicit
    assert max_err_K_brioschi < Decimal("1e-55"), max_err_K_brioschi

    print(f"[PASS] Part (b) First fundamental form E,F,G,EG-F^2: max_err={max_err_I:.2e}")
    print(f"[PASS] Part (b) Second fundamental form L,M,N: max_err={max_err_II:.2e}")
    print(f"[PASS] Part (b) Weingarten -f_i.n_j cross-check: max_err={max_err_weingarten:.2e}")
    print(f"[PASS] Part (b) Gaussian curvature (parametric): max_err={max_err_K_param:.2e}")
    print(f"[PASS] Part (b) Gaussian curvature (implicit y^2-xz^2=0): max_err={max_err_K_implicit:.2e}")
    print(f"[PASS] Part (b) Gaussian curvature (intrinsic Brioschi): max_err={max_err_K_brioschi:.2e}")


if __name__ == "__main__":
    test_part_a_geometry()
    test_part_b_fundamental_forms_and_curvature()
    print("ALL CHECKS PASSED FOR IB/2015/P2/q14F.")
