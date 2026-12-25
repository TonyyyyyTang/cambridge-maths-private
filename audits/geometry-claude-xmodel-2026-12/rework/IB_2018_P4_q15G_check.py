#!/usr/bin/env python3
"""Independent 60-digit Decimal verification for IB/2018/P4/q15G (Möbius strip Gaussian curvature).

Pure Python standard library only. Uses 2nd-order bivariate automatic differentiation (Jet2)
on the raw parametrization sigma(u, v) = (Q sin u, Q cos u, v cos(u/2)), Q = 2 - v sin(u/2),
cross-checked against finite differences, our moving-frame analytic formulas, the direct
fundamental-form formula K = (LN - M^2)/(EG - F^2), and the intrinsic orthogonal-coordinate
formula K = -(sqrt(E))_vv / sqrt(E).
"""

from decimal import Decimal, getcontext
import random

getcontext().prec = 64

ZERO = Decimal(0)
ONE = Decimal(1)
TWO = Decimal(2)
FOUR = Decimal(4)
HALF = Decimal("0.5")
QUARTER = Decimal("0.25")
TOL = Decimal("1e-48")


def dec_pi() -> Decimal:
    """Compute pi to full working precision using Machin's formula."""
    def atan_recip(n: int) -> Decimal:
        x = ONE / Decimal(n)
        x2 = x * x
        term = x
        total = term
        k = 1
        while True:
            term = -term * x2
            add = term / Decimal(2 * k + 1)
            if abs(add) < Decimal("1e-63"):
                break
            total += add
            k += 1
        return total

    return FOUR * (FOUR * atan_recip(5) - atan_recip(239))


PI = dec_pi()
TWO_PI = TWO * PI


def dec_sin_cos(x: Decimal) -> tuple[Decimal, Decimal]:
    """High-precision (sin(x), cos(x)) via range reduction and Taylor series."""
    # Reduce x modulo 2*pi to [-pi, pi]
    k = (x / TWO_PI).to_integral_value()
    r = x - k * TWO_PI
    r2 = r * r

    # sin(r)
    term = r
    s = term
    n = 1
    while True:
        term = -term * r2 / Decimal((2 * n) * (2 * n + 1))
        if abs(term) < Decimal("1e-63"):
            break
        s += term
        n += 1

    # cos(r)
    term = ONE
    c = term
    n = 1
    while True:
        term = -term * r2 / Decimal((2 * n - 1) * (2 * n))
        if abs(term) < Decimal("1e-63"):
            break
        c += term
        n += 1

    return s, c


class Jet2:
    """Bivariate 2nd-order Taylor jet (f, f_u, f_v, f_uu, f_uv, f_vv)."""

    __slots__ = ("v", "du", "dv", "duu", "duv", "dvv")

    def __init__(self, v, du=ZERO, dv=ZERO, duu=ZERO, duv=ZERO, dvv=ZERO):
        self.v = Decimal(v)
        self.du = Decimal(du)
        self.dv = Decimal(dv)
        self.duu = Decimal(duu)
        self.duv = Decimal(duv)
        self.dvv = Decimal(dvv)

    @staticmethod
    def const(c) -> "Jet2":
        return Jet2(Decimal(c))

    @staticmethod
    def var_u(u: Decimal) -> "Jet2":
        return Jet2(u, du=ONE)

    @staticmethod
    def var_v(v: Decimal) -> "Jet2":
        return Jet2(v, dv=ONE)

    def _coerce(self, other) -> "Jet2":
        return other if isinstance(other, Jet2) else Jet2.const(other)

    def __neg__(self) -> "Jet2":
        return Jet2(-self.v, -self.du, -self.dv, -self.duu, -self.duv, -self.dvv)

    def __add__(self, other) -> "Jet2":
        o = self._coerce(other)
        return Jet2(
            self.v + o.v,
            self.du + o.du,
            self.dv + o.dv,
            self.duu + o.duu,
            self.duv + o.duv,
            self.dvv + o.dvv,
        )

    def __radd__(self, other) -> "Jet2":
        return self.__add__(other)

    def __sub__(self, other) -> "Jet2":
        o = self._coerce(other)
        return Jet2(
            self.v - o.v,
            self.du - o.du,
            self.dv - o.dv,
            self.duu - o.duu,
            self.duv - o.duv,
            self.dvv - o.dvv,
        )

    def __rsub__(self, other) -> "Jet2":
        return self._coerce(other).__sub__(self)

    def __mul__(self, other) -> "Jet2":
        o = self._coerce(other)
        return Jet2(
            self.v * o.v,
            self.du * o.v + self.v * o.du,
            self.dv * o.v + self.v * o.dv,
            self.duu * o.v + TWO * self.du * o.du + self.v * o.duu,
            self.duv * o.v + self.du * o.dv + self.dv * o.du + self.v * o.duv,
            self.dvv * o.v + TWO * self.dv * o.dv + self.v * o.dvv,
        )

    def __rmul__(self, other) -> "Jet2":
        return self.__mul__(other)

    def __truediv__(self, other) -> "Jet2":
        o = self._coerce(other)
        # Compute 1/o via composition g(y) = 1/y, g' = -1/y^2, g'' = 2/y^3
        inv = ONE / o.v
        g1 = -inv * inv
        g2 = TWO * inv * inv * inv
        rec = Jet2(
            inv,
            g1 * o.du,
            g1 * o.dv,
            g2 * o.du * o.du + g1 * o.duu,
            g2 * o.du * o.dv + g1 * o.duv,
            g2 * o.dv * o.dv + g1 * o.dvv,
        )
        return self * rec

    def __rtruediv__(self, other) -> "Jet2":
        return self._coerce(other).__truediv__(self)

    def sin(self) -> "Jet2":
        s, c = dec_sin_cos(self.v)
        return Jet2(
            s,
            c * self.du,
            c * self.dv,
            -s * self.du * self.du + c * self.duu,
            -s * self.du * self.dv + c * self.duv,
            -s * self.dv * self.dv + c * self.dvv,
        )

    def cos(self) -> "Jet2":
        s, c = dec_sin_cos(self.v)
        return Jet2(
            c,
            -s * self.du,
            -s * self.dv,
            -c * self.du * self.du - s * self.duu,
            -c * self.du * self.dv - s * self.duv,
            -c * self.dv * self.dv - s * self.dvv,
        )

    def sqrt(self) -> "Jet2":
        r = self.v.sqrt()
        g1 = HALF / r
        g2 = -QUARTER / (r * self.v)
        return Jet2(
            r,
            g1 * self.du,
            g1 * self.dv,
            g2 * self.du * self.du + g1 * self.duu,
            g2 * self.du * self.dv + g1 * self.duv,
            g2 * self.dv * self.dv + g1 * self.dvv,
        )


def dot(a: tuple[Decimal, Decimal, Decimal], b: tuple[Decimal, Decimal, Decimal]) -> Decimal:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(
    a: tuple[Decimal, Decimal, Decimal], b: tuple[Decimal, Decimal, Decimal]
) -> tuple[Decimal, Decimal, Decimal]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def vec_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vec_norm_inf(a) -> Decimal:
    return max(abs(a[0]), abs(a[1]), abs(a[2]))


def sigma_raw(u: Decimal, v: Decimal) -> tuple[Decimal, Decimal, Decimal]:
    su, cu = dec_sin_cos(u)
    sh, ch = dec_sin_cos(u * HALF)
    Q = TWO - v * sh
    return (Q * su, Q * cu, v * ch)


def sigma_jet(u: Decimal, v: Decimal):
    uj = Jet2.var_u(u)
    vj = Jet2.var_v(v)
    half_u = uj * HALF
    Q = Jet2.const(TWO) - vj * half_u.sin()
    x = Q * uj.sin()
    y = Q * uj.cos()
    z = vj * half_u.cos()
    return (x, y, z), Q


def check_finite_differences(u: Decimal, v: Decimal):
    """Cross-check Jet2 partial derivatives against 4th-order central finite differences."""
    h = Decimal("1e-10")
    (x, y, z), _ = sigma_jet(u, v)

    def eval_pt(uu, vv):
        return sigma_raw(uu, vv)

    # 4th-order central differences for 1st and 2nd partials
    p_u2 = eval_pt(u + TWO * h, v)
    p_u1 = eval_pt(u + h, v)
    p_0 = eval_pt(u, v)
    p_mu1 = eval_pt(u - h, v)
    p_mu2 = eval_pt(u - TWO * h, v)

    p_v2 = eval_pt(u, v + TWO * h)
    p_v1 = eval_pt(u, v + h)
    p_mv1 = eval_pt(u, v - h)
    p_mv2 = eval_pt(u, v - TWO * h)

    fd_u = tuple((-p_u2[i] + Decimal(8) * p_u1[i] - Decimal(8) * p_mu1[i] + p_mu2[i]) / (Decimal(12) * h) for i in range(3))
    fd_v = tuple((-p_v2[i] + Decimal(8) * p_v1[i] - Decimal(8) * p_mv1[i] + p_mv2[i]) / (Decimal(12) * h) for i in range(3))
    fd_uu = tuple((-p_u2[i] + Decimal(16) * p_u1[i] - Decimal(30) * p_0[i] + Decimal(16) * p_mu1[i] - p_mu2[i]) / (Decimal(12) * h * h) for i in range(3))
    fd_vv = tuple((-p_v2[i] + Decimal(16) * p_v1[i] - Decimal(30) * p_0[i] + Decimal(16) * p_mv1[i] - p_mv2[i]) / (Decimal(12) * h * h) for i in range(3))

    p_pp = eval_pt(u + h, v + h)
    p_pm = eval_pt(u + h, v - h)
    p_mp = eval_pt(u - h, v + h)
    p_mm = eval_pt(u - h, v - h)
    fd_uv = tuple((p_pp[i] - p_pm[i] - p_mp[i] + p_mm[i]) / (FOUR * h * h) for i in range(3))

    su = (x.du, y.du, z.du)
    sv = (x.dv, y.dv, z.dv)
    suu = (x.duu, y.duu, z.duu)
    suv = (x.duv, y.duv, z.duv)
    svv = (x.dvv, y.dvv, z.dvv)

    assert vec_norm_inf(vec_sub(su, fd_u)) < Decimal("1e-25")
    assert vec_norm_inf(vec_sub(sv, fd_v)) < Decimal("1e-25")
    assert vec_norm_inf(vec_sub(suu, fd_uu)) < Decimal("1e-20")
    assert vec_norm_inf(vec_sub(svv, fd_vv)) < Decimal("1e-20")
    assert vec_norm_inf(vec_sub(suv, fd_uv)) < Decimal("1e-15")


def verify_point(u: Decimal, v: Decimal, label: str) -> dict:
    assert ZERO < u < TWO_PI, f"{label}: u out of (0, 2*pi)"
    (x, y, z), Qj = sigma_jet(u, v)

    su = (x.du, y.du, z.du)
    sv = (x.dv, y.dv, z.dv)
    suu = (x.duu, y.duu, z.duu)
    suv = (x.duv, y.duv, z.duv)
    svv = (x.dvv, y.dvv, z.dvv)

    # Moving right-handed orthonormal frame (u1, u2, u3)
    sin_u, cos_u = dec_sin_cos(u)
    s, c = dec_sin_cos(u * HALF)
    Q = TWO - v * s
    assert abs(Q - Qj.v) < TOL

    u1 = (cos_u, -sin_u, ZERO)
    u2 = (sin_u, cos_u, ZERO)
    u3 = (ZERO, ZERO, ONE)

    # Verify frame orthonormality and right-handedness
    assert abs(dot(u1, u1) - ONE) < TOL
    assert abs(dot(u2, u2) - ONE) < TOL
    assert abs(dot(u3, u3) - ONE) < TOL
    assert abs(dot(u1, u2)) < TOL
    assert vec_norm_inf(vec_sub(cross(u1, u2), u3)) < TOL

    def lincomb(a1, a2, a3):
        return tuple(a1 * u1[i] + a2 * u2[i] + a3 * u3[i] for i in range(3))

    # Compare analytic moving-frame formulas with autodiff
    su_ana = lincomb(Q, -HALF * v * c, -HALF * v * s)
    sv_ana = lincomb(ZERO, -s, c)
    suu_ana = lincomb(-v * c, QUARTER * v * s - Q, -QUARTER * v * c)
    suv_ana = lincomb(-s, -HALF * c, -HALF * s)
    svv_ana = (ZERO, ZERO, ZERO)

    assert vec_norm_inf(vec_sub(su, su_ana)) < TOL, f"{label}: sigma_u mismatch"
    assert vec_norm_inf(vec_sub(sv, sv_ana)) < TOL, f"{label}: sigma_v mismatch"
    assert vec_norm_inf(vec_sub(suu, suu_ana)) < TOL, f"{label}: sigma_uu mismatch"
    assert vec_norm_inf(vec_sub(suv, suv_ana)) < TOL, f"{label}: sigma_uv mismatch"
    assert vec_norm_inf(vec_sub(svv, svv_ana)) < TOL, f"{label}: sigma_vv mismatch"

    # First fundamental form from autodiff
    E = dot(su, su)
    F = dot(su, sv)
    G = dot(sv, sv)
    E_formula = v * v / FOUR + Q * Q
    assert abs(E - E_formula) < TOL, f"{label}: E mismatch"
    assert abs(F) < TOL, f"{label}: F != 0"
    assert abs(G - ONE) < TOL, f"{label}: G != 1"

    disc = E * G - F * F
    assert abs(disc - E_formula) < TOL
    assert disc >= Decimal("0.8") - TOL, f"{label}: disc below global lower bound 4/5"

    # Cross product and unit normal
    n_raw = cross(su, sv)
    n_raw_ana = lincomb(-HALF * v, -Q * c, -Q * s)
    assert vec_norm_inf(vec_sub(n_raw, n_raw_ana)) < TOL, f"{label}: sigma_u x sigma_v mismatch"

    norm_n = dot(n_raw, n_raw).sqrt()
    assert abs(norm_n * norm_n - disc) < TOL
    n = tuple(comp / norm_n for comp in n_raw)

    # Scalar triple product det(sigma_u, sigma_v, sigma_uv) = (sigma_u x sigma_v) . sigma_uv
    triple = dot(n_raw, suv)
    assert abs(triple - ONE) < TOL, f"{label}: det(sigma_u, sigma_v, sigma_uv) != 1 (got {triple})"

    # Second fundamental form
    L = dot(suu, n)
    M = dot(suv, n)
    N = dot(svv, n)

    L_formula = (v * v / TWO + Q * Q) * c / norm_n
    M_formula = ONE / norm_n
    assert abs(L - L_formula) < TOL, f"{label}: L mismatch"
    assert abs(M - M_formula) < TOL, f"{label}: M mismatch"
    assert abs(N) < TOL, f"{label}: N != 0"

    # Method 1: K = (LN - M^2) / (EG - F^2)
    K_direct = (L * N - M * M) / disc
    K_target = -ONE / (E_formula * E_formula)
    err_direct = abs(K_direct - K_target)
    assert err_direct < TOL, f"{label}: K_direct mismatch ({err_direct})"

    # Method 2: Intrinsic orthogonal-coordinate formula K = -(sqrt(E))_vv / sqrt(E) via Jet2
    uj = Jet2.var_u(u)
    vj = Jet2.var_v(v)
    Ej = vj * vj / FOUR + (TWO - vj * (uj * HALF).sin()) * (TWO - vj * (uj * HALF).sin())
    sqrtEj = Ej.sqrt()
    K_intrinsic = -sqrtEj.dvv / sqrtEj.v
    err_intrinsic = abs(K_intrinsic - K_target)
    assert err_intrinsic < TOL, f"{label}: K_intrinsic mismatch ({err_intrinsic})"

    # Also verify algebraic identity E_v^2 - 2 E E_vv == -4
    ident = Ej.dv * Ej.dv - TWO * Ej.v * Ej.dvv
    assert abs(ident + FOUR) < TOL, f"{label}: E_v^2 - 2 E E_vv != -4 (got {ident})"

    return {
        "label": label,
        "E": E,
        "K": K_direct,
        "err_direct": err_direct,
        "err_intrinsic": err_intrinsic,
    }


def main():
    # 1. Cross-check Jet2 engine against finite differences
    check_finite_differences(Decimal("1.2345"), Decimal("-2.71828"))
    check_finite_differences(Decimal("4.9"), Decimal("13.5"))
    print("Finite-difference cross-check of Jet2 autodiff: PASS")

    # 2. Verify global self-intersection example (still regular immersion at both points!)
    u1, v1 = PI / Decimal(3), Decimal(-4)
    u2, v2 = FOUR * PI / Decimal(3), FOUR * Decimal(3).sqrt()
    p1 = sigma_raw(u1, v1)
    p2 = sigma_raw(u2, v2)
    assert vec_norm_inf(vec_sub(p1, p2)) < TOL
    print(f"Self-intersection check sigma(pi/3, -4) == sigma(4*pi/3, 4*sqrt(3)): PASS (max diff = {vec_norm_inf(vec_sub(p1, p2)):.2e})")

    # 3. Comprehensive deterministic + special-case + random test points in U = (0, 2*pi) x R
    cases = [
        ("v=0, u=1", Decimal("1"), ZERO),
        ("v=0, u=pi/2", PI * HALF, ZERO),
        ("v=0, u=pi", PI, ZERO),
        ("v=0, u=5", Decimal("5"), ZERO),
        ("Q=0, u=pi, v=2", PI, TWO),
        ("Q=0, u=pi/3, v=4", PI / Decimal(3), FOUR),
        ("Q=0, u=5*pi/3, v=4", Decimal(5) * PI / Decimal(3), FOUR),
        ("min E=4/5 (u=pi, v=8/5)", PI, Decimal("1.6")),
        ("self-int pt 1 (pi/3, -4)", u1, v1),
        ("self-int pt 2 (4*pi/3, 4*sqrt(3))", u2, v2),
        ("large +v (u=2.1, v=100)", Decimal("2.1"), Decimal("100")),
        ("large -v (u=3.7, v=-100)", Decimal("3.7"), Decimal("-100")),
        ("very large v (u=0.5, v=1000)", Decimal("0.5"), Decimal("1000")),
        ("near u=0 (u=1e-6, v=7)", Decimal("1e-6"), Decimal("7")),
        ("near u=2*pi (u=2*pi-1e-6, v=-7)", TWO_PI - Decimal("1e-6"), Decimal("-7")),
    ]

    rng = random.Random(20180415)
    for idx in range(25):
        u_rand = Decimal(str(rng.uniform(0.01, 6.27)))
        v_rand = Decimal(str(rng.uniform(-50.0, 50.0)))
        cases.append((f"rand_{idx:02d}", u_rand, v_rand))

    max_err_direct = ZERO
    max_err_intrinsic = ZERO
    min_E_seen = None

    for label, u, v in cases:
        res = verify_point(u, v, label)
        if res["err_direct"] > max_err_direct:
            max_err_direct = res["err_direct"]
        if res["err_intrinsic"] > max_err_intrinsic:
            max_err_intrinsic = res["err_intrinsic"]
        if min_E_seen is None or res["E"] < min_E_seen:
            min_E_seen = res["E"]

    # Check exact value at min E point (u=pi, v=8/5): E = 4/5, K = -25/16
    res_min = verify_point(PI, Decimal("1.6"), "exact_min_E")
    assert abs(res_min["E"] - Decimal("0.8")) < TOL
    assert abs(res_min["K"] - Decimal("-1.5625")) < TOL

    print(f"Verified {len(cases)} points across U = (0, 2*pi) x R (64-digit Decimal precision): ALL PASS")
    print(f"  max |K_direct - (-1/(v^2/4 + Q^2)^2)|    = {max_err_direct:.3e}")
    print(f"  max |K_intrinsic - (-1/(v^2/4 + Q^2)^2)| = {max_err_intrinsic:.3e}")
    print(f"  min observed EG - F^2 = {min_E_seen:.10f} (exact infimum = 4/5 = 0.8)")
    print(f"  exact check at (pi, 8/5): E = {res_min['E']:.6f}, K = {res_min['K']:.6f} (= -25/16)")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
