#!/usr/bin/env python3
"""Independent pure-Python (stdlib-only) verification for IB/2019/P2/q14E.

Uses 50-digit Decimal arithmetic and exact 2nd-order automatic differentiation
(2-variable jets for parametric surfaces, 3-variable jets for implicit surfaces)
to verify:
  1. Parametrisation sigma(u, v) lies on C and satisfies E, F, G, L, M, N, K.
  2. Explicit continuous inverse charts on U1..U4 recover (u, v) and cover C.
  3. Direct implicit-surface Gaussian curvature of C via the bordered Hessian
     matches K = cos(u) / (2*sqrt(2) + cos(u)) = 1 - 4 / sqrt(2x^2 + 2y^2).
  4. Orthogonal transformation T in SO(3) satisfies A^T A = I, det(A) = +1,
     and maps the second surface S' bijectively onto C (F_{S'}(p) == F_C(T(p))).
  5. Direct implicit-surface Gaussian curvature of S' (computed purely from
     the raw implicit equation of S', without using T) equals K_C(T(p)),
     vanishes identically on the two claimed K=0 circles Gamma_+ and Gamma_-,
     and is nonzero everywhere else on S'.
"""

from decimal import Decimal, getcontext
import math

getcontext().prec = 55

ZERO = Decimal(0)
ONE = Decimal(1)
TWO = Decimal(2)
FOUR = Decimal(4)
EIGHT = Decimal(8)
SIXTEEN = Decimal(16)
SQRT2 = TWO.sqrt()


def dec_pi():
    """Compute pi to full Decimal precision via Machin's formula."""
    def atan_inv(n):
        inv = ONE / Decimal(n)
        inv2 = inv * inv
        term = inv
        total = term
        k = 1
        while True:
            term = -term * inv2
            add = term / Decimal(2 * k + 1)
            new_total = total + add
            if new_total == total:
                break
            total = new_total
            k += 1
        return total
    return FOUR * (FOUR * atan_inv(5) - atan_inv(239))


PI = dec_pi()


def dec_sin_cos(x):
    """Compute (sin(x), cos(x)) to full Decimal precision via Taylor series."""
    two_pi = TWO * PI
    x = x % two_pi
    if x > PI:
        x -= two_pi
    x2 = x * x
    # sin(x)
    s_term = x
    s_sum = s_term
    k = 1
    while True:
        s_term = -s_term * x2 / Decimal((2 * k) * (2 * k + 1))
        new_sum = s_sum + s_term
        if new_sum == s_sum:
            break
        s_sum = new_sum
        k += 1
    # cos(x)
    c_term = ONE
    c_sum = c_term
    k = 1
    while True:
        c_term = -c_term * x2 / Decimal((2 * k - 1) * (2 * k))
        new_sum = c_sum + c_term
        if new_sum == c_sum:
            break
        c_sum = new_sum
        k += 1
    return s_sum, c_sum


def dec_atan(x):
    """Compute atan(x) for arbitrary Decimal x."""
    if x < 0:
        return -dec_atan(-x)
    if x > ONE:
        return PI / TWO - dec_atan(ONE / x)
    # Range reduction: atan(x) = 2 * atan(x / (1 + sqrt(1 + x^2)))
    if x > Decimal("0.2"):
        return TWO * dec_atan(x / (ONE + (ONE + x * x).sqrt()))
    x2 = x * x
    term = x
    total = term
    k = 1
    while True:
        term = -term * x2
        add = term / Decimal(2 * k + 1)
        new_total = total + add
        if new_total == total:
            break
        total = new_total
        k += 1
    return total


# ---------------------------------------------------------------------------
# 2nd-order 2-variable Jet arithmetic: (f, fu, fv, fuu, fuv, fvv)
# ---------------------------------------------------------------------------
class Jet2:
    __slots__ = ("v", "du", "dv", "duu", "duv", "dvv")

    def __init__(self, v, du=ZERO, dv=ZERO, duu=ZERO, duv=ZERO, dvv=ZERO):
        self.v = v
        self.du = du
        self.dv = dv
        self.duu = duu
        self.duv = duv
        self.dvv = dvv

    def __add__(self, other):
        if not isinstance(other, Jet2):
            other = Jet2(other)
        return Jet2(
            self.v + other.v,
            self.du + other.du,
            self.dv + other.dv,
            self.duu + other.duu,
            self.duv + other.duv,
            self.dvv + other.dvv,
        )

    def __radd__(self, other):
        return self.__add__(other)

    def __mul__(self, other):
        if not isinstance(other, Jet2):
            other = Jet2(other)
        return Jet2(
            self.v * other.v,
            self.du * other.v + self.v * other.du,
            self.dv * other.v + self.v * other.dv,
            self.duu * other.v + TWO * self.du * other.du + self.v * other.duu,
            self.duv * other.v + self.du * other.dv + self.dv * other.du + self.v * other.duv,
            self.dvv * other.v + TWO * self.dv * other.dv + self.v * other.dvv,
        )

    def __rmul__(self, other):
        return self.__mul__(other)


def jet2_sin(j):
    s, c = dec_sin_cos(j.v)
    return Jet2(
        s,
        c * j.du,
        c * j.dv,
        c * j.duu - s * j.du * j.du,
        c * j.duv - s * j.du * j.dv,
        c * j.dvv - s * j.dv * j.dv,
    )


def jet2_cos(j):
    s, c = dec_sin_cos(j.v)
    return Jet2(
        c,
        -s * j.du,
        -s * j.dv,
        -s * j.duu - c * j.du * j.du,
        -s * j.duv - c * j.du * j.dv,
        -s * j.dvv - c * j.dv * j.dv,
    )


# ---------------------------------------------------------------------------
# 2nd-order 3-variable Jet arithmetic: value, grad (3), hess (3x3)
# ---------------------------------------------------------------------------
class Jet3:
    __slots__ = ("v", "g", "h")

    def __init__(self, v, g=None, h=None):
        self.v = v
        self.g = g if g is not None else [ZERO, ZERO, ZERO]
        self.h = h if h is not None else [[ZERO] * 3 for _ in range(3)]

    def __add__(self, other):
        if not isinstance(other, Jet3):
            other = Jet3(other)
        return Jet3(
            self.v + other.v,
            [self.g[i] + other.g[i] for i in range(3)],
            [[self.h[i][j] + other.h[i][j] for j in range(3)] for i in range(3)],
        )

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if not isinstance(other, Jet3):
            other = Jet3(other)
        return Jet3(
            self.v - other.v,
            [self.g[i] - other.g[i] for i in range(3)],
            [[self.h[i][j] - other.h[i][j] for j in range(3)] for i in range(3)],
        )

    def __mul__(self, other):
        if not isinstance(other, Jet3):
            other = Jet3(other)
        return Jet3(
            self.v * other.v,
            [self.g[i] * other.v + self.v * other.g[i] for i in range(3)],
            [
                [
                    self.h[i][j] * other.v
                    + self.g[i] * other.g[j]
                    + self.g[j] * other.g[i]
                    + self.v * other.h[i][j]
                    for j in range(3)
                ]
                for i in range(3)
            ],
        )

    def __rmul__(self, other):
        return self.__mul__(other)


def jet3_sqrt(j):
    r = j.v.sqrt()
    inv_2r = ONE / (TWO * r)
    inv_4r3 = ONE / (FOUR * r * j.v)
    return Jet3(
        r,
        [j.g[i] * inv_2r for i in range(3)],
        [[j.h[i][k] * inv_2r - j.g[i] * j.g[k] * inv_4r3 for k in range(3)] for i in range(3)],
    )


def det4(M):
    """Exact 4x4 determinant via Bareiss / Gaussian elimination in Decimal."""
    A = [row[:] for row in M]
    n = 4
    sign = ONE
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(A[r][col]))
        if A[pivot][col] == ZERO:
            return ZERO
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            sign = -sign
        for r in range(col + 1, n):
            factor = A[r][col] / A[col][col]
            for c in range(col, n):
                A[r][c] -= factor * A[col][c]
    prod = sign
    for i in range(n):
        prod *= A[i][i]
    return prod


def implicit_gaussian_curvature(F_func, x, y, z):
    """Compute K directly from F(x, y, z) = 0 using the bordered Hessian formula:
    K = -det([[H_F, grad F], [grad F^T, 0]]) / ||grad F||^4.
    """
    jx = Jet3(x, [ONE, ZERO, ZERO])
    jy = Jet3(y, [ZERO, ONE, ZERO])
    jz = Jet3(z, [ZERO, ZERO, ONE])
    jf = F_func(jx, jy, jz)
    g = jf.g
    h = jf.h
    gnorm2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2]
    assert gnorm2 > Decimal("1e-20"), f"Singular gradient at ({x}, {y}, {z})"
    B = [
        [h[0][0], h[0][1], h[0][2], g[0]],
        [h[1][0], h[1][1], h[1][2], g[1]],
        [h[2][0], h[2][1], h[2][2], g[2]],
        [g[0], g[1], g[2], ZERO],
    ]
    return jf.v, -det4(B) / (gnorm2 * gnorm2)


def F_C_jet(x, y, z):
    inner = jet3_sqrt(TWO * x * x + TWO * y * y) - FOUR
    return inner * inner + TWO * z * z - TWO


def F_Sprime_jet(x, y, z):
    inner = jet3_sqrt(x * x + TWO * x * z + z * z + TWO * y * y) - FOUR
    diff = z - x
    return inner * inner + diff * diff - TWO


def dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross3(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def sigma_C_jet(u_val, v_val):
    a = TWO * SQRT2
    u = Jet2(u_val, du=ONE)
    v = Jet2(v_val, dv=ONE)
    r = a + jet2_cos(u)
    x = r * jet2_cos(v)
    y = r * jet2_sin(v)
    z = jet2_sin(u)
    return x, y, z


def T_map(x, y, z):
    return ((x + z) / SQRT2, y, (z - x) / SQRT2)


def T_inv(X, Y, Z):
    return ((X - Z) / SQRT2, Y, (X + Z) / SQRT2)


def main():
    tol = Decimal("1e-45")
    a = TWO * SQRT2

    # 1. Verify orthogonal transformation A in SO(3)
    inv_s2 = ONE / SQRT2
    A = [
        [inv_s2, ZERO, inv_s2],
        [ZERO, ONE, ZERO],
        [-inv_s2, ZERO, inv_s2],
    ]
    # Check A^T A = I
    for i in range(3):
        for j in range(3):
            val = sum(A[k][i] * A[k][j] for k in range(3))
            expected = ONE if i == j else ZERO
            assert abs(val - expected) < tol, f"A^T A mismatch at ({i},{j})"
    detA = (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )
    assert abs(detA - ONE) < tol, f"det(A) = {detA}"
    print("[PASS] Transformation T is in SO(3): A^T A = I and det(A) = +1 (err < 1e-45).")

    # Check F_{S'}(x, y, z) == F_C(T(x, y, z)) at generic points in R^3
    max_id_err = ZERO
    for ix in range(-3, 4):
        for iy in range(-2, 3):
            for iz in range(-3, 4):
                x = Decimal(ix) + Decimal("0.37")
                y = Decimal(iy) + Decimal("1.13")
                z = Decimal(iz) - Decimal("0.29")
                X, Y, Z = T_map(x, y, z)
                lhs = ((x * x + TWO * x * z + z * z + TWO * y * y).sqrt() - FOUR) ** 2 + (z - x) ** 2 - TWO
                rhs = ((TWO * X * X + TWO * Y * Y).sqrt() - FOUR) ** 2 + TWO * Z * Z - TWO
                err = abs(lhs - rhs)
                if err > max_id_err:
                    max_id_err = err
                # Check T_inv(T(p)) == p
                x2, y2, z2 = T_inv(X, Y, Z)
                assert abs(x2 - x) < tol and abs(y2 - y) < tol and abs(z2 - z) < tol
    assert max_id_err < tol
    print(f"[PASS] Identity F_{{S'}}(p) = F_C(T(p)) verified on 245 points in R^3 (max err = {max_id_err:.2e}).")

    # 2. Verify parametrisation sigma(u, v), I, II, K, and implicit-surface K on C
    u_vals = [
        ZERO,
        PI / Decimal(6),
        PI / FOUR,
        PI / TWO,
        Decimal(2) * PI / Decimal(3),
        PI,
        Decimal(4) * PI / Decimal(3),
        Decimal(3) * PI / TWO,
        Decimal("1.23456789"),
        Decimal("-2.718281828"),
    ]
    v_vals = [
        ZERO,
        PI / Decimal(5),
        PI / TWO,
        PI,
        Decimal("4.1234567"),
        Decimal("-1.6180339"),
    ]

    max_err_F = ZERO
    max_err_I = ZERO
    max_err_II = ZERO
    max_err_K_param = ZERO
    max_err_K_cart = ZERO
    max_err_K_imp_C = ZERO
    max_err_K_imp_Sp = ZERO

    for u_val in u_vals:
        su, cu = dec_sin_cos(u_val)
        for v_val in v_vals:
            jx, jy, jz = sigma_C_jet(u_val, v_val)
            X, Y, Z = jx.v, jy.v, jz.v

            # First derivatives
            su_vec = (jx.du, jy.du, jz.du)
            sv_vec = (jx.dv, jy.dv, jz.dv)
            E = dot3(su_vec, su_vec)
            F = dot3(su_vec, sv_vec)
            G = dot3(sv_vec, sv_vec)

            expected_E = ONE
            expected_F = ZERO
            expected_G = (a + cu) ** 2
            max_err_I = max(max_err_I, abs(E - expected_E), abs(F - expected_F), abs(G - expected_G))

            # Unit normal n = (sigma_u x sigma_v) / ||sigma_u x sigma_v||
            cr = cross3(su_vec, sv_vec)
            norm_cr = dot3(cr, cr).sqrt()
            assert abs(norm_cr - (a + cu)) < tol
            n_vec = (cr[0] / norm_cr, cr[1] / norm_cr, cr[2] / norm_cr)

            # Second derivatives
            suu_vec = (jx.duu, jy.duu, jz.duu)
            suv_vec = (jx.duv, jy.duv, jz.duv)
            svv_vec = (jx.dvv, jy.dvv, jz.dvv)
            L = dot3(suu_vec, n_vec)
            M = dot3(suv_vec, n_vec)
            N = dot3(svv_vec, n_vec)

            expected_L = ONE
            expected_M = ZERO
            expected_N = (a + cu) * cu
            max_err_II = max(max_err_II, abs(L - expected_L), abs(M - expected_M), abs(N - expected_N))

            K_param = (L * N - M * M) / (E * G - F * F)
            K_formula = cu / (a + cu)
            K_cart = ONE - FOUR / (TWO * X * X + TWO * Y * Y).sqrt()

            max_err_K_param = max(max_err_K_param, abs(K_param - K_formula))
            max_err_K_cart = max(max_err_K_cart, abs(K_cart - K_formula))

            # Implicit curvature on C
            fval_C, K_imp_C = implicit_gaussian_curvature(F_C_jet, X, Y, Z)
            max_err_F = max(max_err_F, abs(fval_C))
            max_err_K_imp_C = max(max_err_K_imp_C, abs(K_imp_C - K_formula))

            # Implicit curvature directly on S' at p = T^{-1}(X, Y, Z)
            x, y, z = T_inv(X, Y, Z)
            fval_Sp, K_imp_Sp = implicit_gaussian_curvature(F_Sprime_jet, x, y, z)
            max_err_F = max(max_err_F, abs(fval_Sp))
            max_err_K_imp_Sp = max(max_err_K_imp_Sp, abs(K_imp_Sp - K_formula))

            # Check K = 0 iff cos(u) == 0
            if abs(cu) > Decimal("1e-10"):
                assert abs(K_imp_Sp) > Decimal("1e-12"), "Unexpected K=0 away from cos u = 0"

    assert max_err_F < tol
    assert max_err_I < tol
    assert max_err_II < tol
    assert max_err_K_param < tol
    assert max_err_K_cart < tol
    assert max_err_K_imp_C < tol
    assert max_err_K_imp_Sp < tol
    print(f"[PASS] Fundamental forms & K verified on {len(u_vals)*len(v_vals)} grid points of C and S':")
    print(f"       max |F|           = {max_err_F:.2e}")
    print(f"       max |I err|       = {max_err_I:.2e}")
    print(f"       max |II err|      = {max_err_II:.2e}")
    print(f"       max |K_param err| = {max_err_K_param:.2e}")
    print(f"       max |K_cart err|  = {max_err_K_cart:.2e}")
    print(f"       max |K_imp(C)|    = {max_err_K_imp_C:.2e}")
    print(f"       max |K_imp(S')|   = {max_err_K_imp_Sp:.2e}")

    # 3. Verify explicit inverse chart maps on U1..U4 cover all of C
    def inv_angle_0_2pi(c, s):
        return PI - TWO * dec_atan(s / (ONE - c))

    def inv_angle_negpi_pi(c, s):
        return TWO * dec_atan(s / (ONE + c))

    covered_count = 0
    max_inv_err = ZERO
    for iu in range(12):
        u0 = TWO * PI * Decimal(iu) / Decimal(12)
        for iv in range(12):
            v0 = TWO * PI * Decimal(iv) / Decimal(12)
            su, cu = dec_sin_cos(u0)
            sv, cv = dec_sin_cos(v0)
            X = (a + cu) * cv
            Y = (a + cu) * sv
            Z = su
            r = (X * X + Y * Y).sqrt()
            cu_rec = r - a
            su_rec = Z
            cv_rec = X / r
            sv_rec = Y / r

            charts_hit = 0
            for u_branch in ("0_2pi", "negpi_pi"):
                if u_branch == "0_2pi" and abs(ONE - cu_rec) < Decimal("1e-30"):
                    continue
                if u_branch == "negpi_pi" and abs(ONE + cu_rec) < Decimal("1e-30"):
                    continue
                u_rec = inv_angle_0_2pi(cu_rec, su_rec) if u_branch == "0_2pi" else inv_angle_negpi_pi(cu_rec, su_rec)
                for v_branch in ("0_2pi", "negpi_pi"):
                    if v_branch == "0_2pi" and abs(ONE - cv_rec) < Decimal("1e-30"):
                        continue
                    if v_branch == "negpi_pi" and abs(ONE + cv_rec) < Decimal("1e-30"):
                        continue
                    v_rec = inv_angle_0_2pi(cv_rec, sv_rec) if v_branch == "0_2pi" else inv_angle_negpi_pi(cv_rec, sv_rec)
                    # Check sigma(u_rec, v_rec) == (X, Y, Z)
                    su2, cu2 = dec_sin_cos(u_rec)
                    sv2, cv2 = dec_sin_cos(v_rec)
                    X2, Y2, Z2 = (a + cu2) * cv2, (a + cu2) * sv2, su2
                    err = max(abs(X2 - X), abs(Y2 - Y), abs(Z2 - Z))
                    max_inv_err = max(max_inv_err, err)
                    charts_hit += 1
            assert charts_hit >= 1, f"Point (u={u0}, v={v0}) not covered by U1..U4!"
            covered_count += 1
    assert max_inv_err < tol
    print(f"[PASS] Atlas U1..U4 covers all {covered_count} tested points on C; inverse max err = {max_inv_err:.2e}.")

    # 4. Verify the two K=0 circles Gamma_+ and Gamma_- on S' directly
    max_g_F = ZERO
    max_g_K = ZERO
    max_g_imp = ZERO
    max_g_sph = ZERO
    for sign in (+1, -1):
        s_dec = Decimal(sign)
        for k in range(36):
            v = TWO * PI * Decimal(k) / Decimal(36)
            sv, cv = dec_sin_cos(v)
            x = TWO * cv - s_dec / SQRT2
            y = TWO * SQRT2 * sv
            z = TWO * cv + s_dec / SQRT2

            # Check raw implicit equation and implicit Gaussian curvature on S'
            fval, Kval = implicit_gaussian_curvature(F_Sprime_jet, x, y, z)
            max_g_F = max(max_g_F, abs(fval))
            max_g_K = max(max_g_K, abs(Kval))

            # Check implicit equations: (x+z)^2 + 2y^2 = 16 and z - x = sign * sqrt(2)
            err_imp1 = abs((x + z) ** 2 + TWO * y * y - SIXTEEN)
            err_imp2 = abs((z - x) - s_dec * SQRT2)
            max_g_imp = max(max_g_imp, err_imp1, err_imp2)

            # Check sphere-plane form: (x + s/sqrt2)^2 + y^2 + (z - s/sqrt2)^2 = 8
            err_sph = abs((x + s_dec / SQRT2) ** 2 + y * y + (z - s_dec / SQRT2) ** 2 - EIGHT)
            max_g_sph = max(max_g_sph, err_sph)

    assert max_g_F < tol and max_g_K < tol and max_g_imp < tol and max_g_sph < tol
    print("[PASS] Both K=0 circles Gamma_+ and Gamma_- verified on S' (72 points):")
    print(f"       max |F_{{S'}}|     = {max_g_F:.2e}")
    print(f"       max |K_{{S'}}|     = {max_g_K:.2e}")
    print(f"       max |imp eq err| = {max_g_imp:.2e}")
    print(f"       max |sphere err| = {max_g_sph:.2e}")

    # 5. Check extremal values of K on C
    K_outer = ONE / (a + ONE)
    K_inner = -ONE / (a - ONE)
    assert K_outer > ZERO and K_inner < ZERO
    print(f"[INFO] Outer equator K = {K_outer:.12f}; Inner equator K = {K_inner:.12f}.")
    print("ALL CHECKS PASSED FOR IB/2019/P2/q14E.")


if __name__ == "__main__":
    main()
