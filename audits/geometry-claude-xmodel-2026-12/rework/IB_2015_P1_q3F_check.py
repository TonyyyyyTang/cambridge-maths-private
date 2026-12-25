#!/usr/bin/env python3
"""Pure-Python independent verification for IB/2015/P1/q3F.

Verifies:
1. PSL_2(R) acts by isometries on the upper half-plane H = {z : Im(z) > 0}
   with metric ds^2 = |dz|^2 / (Im z)^2.
2. The explicit construction of g in PSL_2(R) mapping any hyperbolic line l1
   and point p1 in l1 to any hyperbolic line l2 and point p2 in l2 (covering
   all 4 combinations of vertical half-lines and semicircles orthogonal to R).
3. Hyperbolic triangle area formula Area(T) = pi - (alpha + beta + gamma)
   via numerical quadrature on an explicit hyperbolic triangle with angles
   30 deg, 30 deg, 45 deg, checking Area(T) = 5*pi/12.
"""

from fractions import Fraction
import cmath
import math
import random


# --- Matrix / Mobius utilities in SL_2(R) ---

def mat_mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat_det(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def mat_inv_sl2(A):
    # Inverse for A in SL_2(R)
    d = mat_det(A)
    assert abs(d - 1.0) < 1e-12, f"Expected det=1, got {d}"
    return ((A[1][1], -A[0][1]), (-A[1][0], A[0][0]))


def mobius(A, z):
    a, b = A[0]
    c, d = A[1]
    return (a * z + b) / (c * z + d)


def mobius_deriv(A, z):
    a, b = A[0]
    c, d = A[1]
    return (a * d - b * c) / ((c * z + d) ** 2)


def hyp_dist(z1, z2):
    # Hyperbolic distance in H: arccosh(1 + |z1 - z2|^2 / (2 Im(z1) Im(z2)))
    val = 1.0 + (abs(z1 - z2) ** 2) / (2.0 * z1.imag * z2.imag)
    return math.acosh(max(1.0, val))


# --- Hyperbolic lines in H ---
# Represented as:
#   ("vertical", x0)              -> {x0 + i*y : y > 0}
#   ("semicircle", c, r)          -> {z in H : |z - c| = r}

def point_on_line(line, z, tol=1e-11):
    if z.imag <= 0:
        return False
    if line[0] == "vertical":
        return abs(z.real - line[1]) < tol
    elif line[0] == "semicircle":
        _, c, r = line
        return abs(abs(z - c) - r) < tol
    raise ValueError(f"Unknown line type: {line}")


def sample_line(line, n=25):
    pts = []
    if line[0] == "vertical":
        x0 = line[1]
        for k in range(1, n + 1):
            y = math.exp(-3.0 + 6.0 * k / (n + 1))
            pts.append(complex(x0, y))
    elif line[0] == "semicircle":
        _, c, r = line
        for k in range(1, n + 1):
            theta = math.pi * k / (n + 1)
            pts.append(complex(c + r * math.cos(theta), r * math.sin(theta)))
    return pts


def map_line_point_to_standard(line, p):
    """Return M in SL_2(R) such that M(line) = i*R_{>0} and M(p) = i."""
    assert point_on_line(line, p), f"Point {p} not on line {line}"
    if line[0] == "vertical":
        x0 = line[1]
        M1 = ((1.0, -x0), (0.0, 1.0))
    else:
        _, c, r = line
        u = c - r
        v = c + r
        s = math.sqrt(v - u)
        M1 = ((1.0 / s, -u / s), (-1.0 / s, v / s))

    p1 = mobius(M1, p)
    assert abs(p1.real) < 1e-11 and p1.imag > 0, f"Expected p1 on i*R_>0, got {p1}"
    y1 = p1.imag
    sy = math.sqrt(y1)
    M2 = ((1.0 / sy, 0.0), (0.0, sy))
    M = mat_mul(M2, M1)
    assert abs(mat_det(M) - 1.0) < 1e-12
    return M


def construct_isometry(line1, p1, line2, p2):
    H1 = map_line_point_to_standard(line1, p1)
    H2 = map_line_point_to_standard(line2, p2)
    return mat_mul(mat_inv_sl2(H2), H1)


# --- Numerical integration (composite Simpson's rule) ---

def simpson(f, a, b, n=20000):
    assert n % 2 == 0
    h = (b - a) / n
    s = f(a) + f(b)
    for k in range(1, n):
        coeff = 4.0 if k % 2 == 1 else 2.0
        s += coeff * f(a + k * h)
    return s * h / 3.0


def test_part_i():
    print("=== Test Part (i): Isometries of H mapping (l1, p1) -> (l2, p2) ===")
    rng = random.Random(20150103)

    # 1. Check metric pullback and distance preservation for random SL_2(R) matrices
    for _ in range(50):
        # Generate random SL_2(R) matrix via Iwasawa-like product
        th = rng.uniform(0, 2 * math.pi)
        t = rng.uniform(-2.0, 2.0)
        lam = math.exp(rng.uniform(-1.5, 1.5))
        R = ((math.cos(th), -math.sin(th)), (math.sin(th), math.cos(th)))
        N = ((1.0, t), (0.0, 1.0))
        A = ((lam, 0.0), (0.0, 1.0 / lam))
        G = mat_mul(mat_mul(N, A), R)
        assert abs(mat_det(G) - 1.0) < 1e-12

        z1 = complex(rng.uniform(-5, 5), rng.uniform(0.1, 5))
        z2 = complex(rng.uniform(-5, 5), rng.uniform(0.1, 5))
        w1 = mobius(G, z1)
        w2 = mobius(G, z2)
        assert w1.imag > 0 and w2.imag > 0
        # Metric pullback: |G'(z)| / Im(G(z)) == 1 / Im(z)
        lhs = abs(mobius_deriv(G, z1)) / w1.imag
        rhs = 1.0 / z1.imag
        assert abs(lhs - rhs) < 1e-12 * max(1.0, rhs)
        # Distance preservation
        d_orig = hyp_dist(z1, z2)
        d_img = hyp_dist(w1, w2)
        assert abs(d_orig - d_img) < 1e-11

    print("PASS: 50 random SL_2(R) matrices preserve H, ds^2, and hyperbolic distance.")

    # 2. Test all 4 combinations of (line1, p1) -> (line2, p2)
    cases = [
        ("vertical->vertical", ("vertical", -2.3), complex(-2.3, 0.7), ("vertical", 4.1), complex(4.1, 3.5)),
        ("vertical->semicircle", ("vertical", 1.5), complex(1.5, 2.2), ("semicircle", -1.0, 2.5),
         complex(-1.0 + 2.5 * math.cos(0.9), 2.5 * math.sin(0.9))),
        ("semicircle->vertical", ("semicircle", 3.2, 1.8),
         complex(3.2 + 1.8 * math.cos(2.1), 1.8 * math.sin(2.1)), ("vertical", -0.5), complex(-0.5, 0.4)),
        ("semicircle->semicircle", ("semicircle", -4.0, 3.0),
         complex(-4.0 + 3.0 * math.cos(0.4), 3.0 * math.sin(0.4)),
         ("semicircle", 2.7, 0.9), complex(2.7 + 0.9 * math.cos(2.6), 0.9 * math.sin(2.6))),
    ]
    for name, l1, p1, l2, p2 in cases:
        G = construct_isometry(l1, p1, l2, p2)
        assert abs(mat_det(G) - 1.0) < 1e-12
        gp1 = mobius(G, p1)
        assert abs(gp1 - p2) < 1e-11, f"{name}: g(p1)={gp1} != p2={p2}"
        # Check forward image of l1 lies on l2
        for z in sample_line(l1):
            assert point_on_line(l2, mobius(G, z)), f"{name}: g({z}) not on l2"
        # Check inverse image of l2 lies on l1
        Ginv = mat_inv_sl2(G)
        for z in sample_line(l2):
            assert point_on_line(l1, mobius(Ginv, z)), f"{name}: g^-1({z}) not on l1"
        print(f"PASS: {name} | det(g)={mat_det(G):.12f}, |g(p1)-p2|={abs(gp1-p2):.2e}")


def test_part_ii():
    print("\n=== Test Part (ii): Area of triangle with angles 30, 30, 45 degrees ===")
    # Exact fraction check in units of pi
    alpha_frac = Fraction(30, 180)
    beta_frac = Fraction(30, 180)
    gamma_frac = Fraction(45, 180)
    area_over_pi = Fraction(1, 1) - (alpha_frac + beta_frac + gamma_frac)
    assert area_over_pi == Fraction(5, 12), f"Expected 5/12, got {area_over_pi}"
    print(f"Exact area / pi = 1 - ({alpha_frac} + {beta_frac} + {gamma_frac}) = {area_over_pi}")

    # Construct explicit triangle T in H with A = i, B = i*y0, C = xC + i*yC
    alpha = math.pi / 6.0   # 30 deg
    beta = math.pi / 6.0    # 30 deg
    gamma = math.pi / 4.0   # 45 deg

    cosh_L = (math.cos(gamma) + math.cos(alpha) * math.cos(beta)) / (math.sin(alpha) * math.sin(beta))
    assert cosh_L > 1.0
    L = math.acosh(cosh_L)
    y0 = math.exp(-L)

    cA = -1.0 / math.tan(alpha)
    rA = 1.0 / math.sin(alpha)
    cB = y0 / math.tan(beta)
    rB = y0 / math.sin(beta)

    xC = (1.0 - y0 * y0) / (2.0 * (1.0 / math.tan(alpha) + y0 / math.tan(beta)))
    yC_sq_A = rA * rA - (xC - cA) ** 2
    yC_sq_B = rB * rB - (xC - cB) ** 2
    assert abs(yC_sq_A - yC_sq_B) < 1e-13 and yC_sq_A > 0
    yC = math.sqrt(yC_sq_A)

    # Verify all three internal angles from unit tangent vectors
    # At A = (0, 1): v_AB = (0, -1), v_AC = (1, cA) / rA
    cos_A = (-cA) / rA
    ang_A = math.acos(cos_A)
    # At B = (0, y0): v_BA = (0, 1), v_BC = (1, cB/y0) / (rB/y0)
    cos_B = cB / rB
    ang_B = math.acos(cos_B)
    # At C = (xC, yC): t_CA = (-yC, xC - cA)/rA, t_CB = (-yC, xC - cB)/rB
    cos_C = (yC * yC + (xC - cA) * (xC - cB)) / (rA * rB)
    ang_C = math.acos(cos_C)

    assert abs(ang_A - alpha) < 1e-13
    assert abs(ang_B - beta) < 1e-13
    assert abs(ang_C - gamma) < 1e-13
    print(
        f"Constructed triangle: A = i, B = {y0:.10f}i, C = {xC:.10f} + {yC:.10f}i\n"
        f"Verified angles (deg): {math.degrees(ang_A):.10f}, {math.degrees(ang_B):.10f}, {math.degrees(ang_C):.10f}"
    )

    # Numerically compute Area(T) = int_0^{xC} int_{f_BC(x)}^{f_AC(x)} dy/y^2 dx
    #                             = int_0^{xC} (1/f_BC(x) - 1/f_AC(x)) dx
    def integrand(x):
        f_AC = math.sqrt(rA * rA - (x - cA) ** 2)
        f_BC = math.sqrt(rB * rB - (x - cB) ** 2)
        assert f_AC >= f_BC - 1e-14
        return 1.0 / f_BC - 1.0 / f_AC

    num_area = simpson(integrand, 0.0, xC, n=20000)
    exact_area = 5.0 * math.pi / 12.0
    err = abs(num_area - exact_area)
    assert err < 1e-12, f"Area mismatch: num={num_area}, exact={exact_area}, err={err}"
    print(f"Numerical area  = {num_area:.15f}")
    print(f"Exact 5*pi/12   = {exact_area:.15f}")
    print(f"Absolute error  = {err:.3e}")
    print("PASS: Area formula and value 5*pi/12 verified.")


if __name__ == "__main__":
    test_part_i()
    test_part_ii()
    print("\nALL CHECKS PASSED.")
