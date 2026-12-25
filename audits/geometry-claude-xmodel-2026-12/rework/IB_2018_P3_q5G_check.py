#!/usr/bin/env python3
"""
Independent pure-Python verification for IB/2018/P3/q5G.
Verifies the hyperbolic Lambert quadrilateral construction and proof in the
upper half-plane model H = {z in C : Im(z) > 0}:
1. Hyperbolic distance formula rho(z1, z2) = 2*atanh(|(z1-z2)/(z1-conj(z2))|):
   - Invariance under PSL(2, R) and reflection z -> -conj(z).
   - Agreement with exact line integrals along vertical lines and semicircles.
2. Normalized Lambert quadrilateral ABCD with right angles at B, C, D:
   - C = i, B = i*lam (lam > 1), D = exp(i*theta) (theta in (0, pi/2)),
     BA on |z| = lam, DA on |z - sec(theta)| = tan(theta).
   - Existence condition: (lam^2 + 1)/2 * cos(theta) < lam  <=>  sinh(BC)*sinh(CD) < 1.
   - Geodesic orthogonality at B, C, D and acute angle at A.
   - Algebraic reduction:
       |(A-D)/(A-conj(D))|^2 = ((lam^2+1)*sin(theta) - 2y) / ((lam^2+1)*sin(theta) + 2y),
       y^2 - lam^2*sin^2(theta) = -((lam^2 - 1)^2 / 4)*cos^2(theta) < 0,
       hence y < lam*sin(theta) and strictly rho(A, D) > rho(B, C).
3. Exact hyperbolic Lambert quadrilateral trigonometry cross-checks:
   - tanh(AD) = tanh(BC)*cosh(CD)
   - sinh(AD) = sinh(BC)*cosh(AB)
   - sinh(AB) = sinh(CD)*cosh(AD)
   - cos(angle BAD) = sinh(BC)*sinh(CD) = tanh(AB)*tanh(AD)
   - Also confirms sinh(AD) > sinh(BC)*cosh(CD) strictly (noting the correct
     identity uses tanh with CD, or sinh with AB).
4. Numerical arc-length integration along the geodesic segment DA agrees with rho(A, D).
"""

import cmath
import math
import random


def hyp_dist_H(z1: complex, z2: complex) -> float:
    assert z1.imag > 0 and z2.imag > 0
    m = abs((z1 - z2) / (z1 - z2.conjugate()))
    return 2.0 * math.atanh(m)


def mobius_psl2r(a: float, b: float, c: float, d: float, z: complex) -> complex:
    return (a * z + b) / (c * z + d)


def simpson_geodesic_arc_length(centre: float, radius: float, phi1: float, phi2: float, n: int = 2000) -> float:
    """
    Numerically integrate ds = |dz|/Im(z) along the semicircle z(phi) = centre + radius*exp(i*phi)
    from phi = phi1 to phi = phi2 using composite Simpson's rule.
    Note: |z'(phi)| = radius, Im(z(phi)) = radius*sin(phi), so integrand is 1/sin(phi).
    """
    assert n % 2 == 0 and n >= 2
    h = (phi2 - phi1) / n
    total = 0.0
    for k in range(n + 1):
        phi = phi1 + k * h
        val = 1.0 / math.sin(phi)
        weight = 1 if (k == 0 or k == n) else (4 if k % 2 == 1 else 2)
        total += weight * val
    return abs(total * h / 3.0)


def build_lambert(lam: float, theta: float):
    assert lam > 1.0 and 0.0 < theta < 0.5 * math.pi
    C = 1j
    B = 1j * lam
    D = complex(math.cos(theta), math.sin(theta))
    sec_t = 1.0 / math.cos(theta)
    tan_t = math.tan(theta)
    x = 0.5 * (lam * lam + 1.0) * math.cos(theta)
    assert x < lam, f"Quadrilateral does not close: x={x} >= lam={lam}"
    y = math.sqrt(lam * lam - x * x)
    A = complex(x, y)
    return A, B, C, D, sec_t, tan_t


def dot2(u: complex, v: complex) -> float:
    return u.real * v.real + u.imag * v.imag


def main():
    rng = random.Random(20180305)

    print("=== 1. Upper Half-Plane Distance Invariance & Special Cases ===")
    for _ in range(25):
        z1 = complex(rng.uniform(-4, 4), rng.uniform(0.2, 5))
        z2 = complex(rng.uniform(-4, 4), rng.uniform(0.2, 5))
        d0 = hyp_dist_H(z1, z2)
        # Reflection z -> -conj(z)
        assert abs(hyp_dist_H(-z1.conjugate(), -z2.conjugate()) - d0) < 1e-13
        # Random SL(2, R) matrix via [[a, b], [c, d]] with ad - bc = 1
        a = rng.uniform(0.5, 2.5)
        b = rng.uniform(-2.0, 2.0)
        c = rng.uniform(-1.5, 1.5)
        d = (1.0 + b * c) / a
        w1 = mobius_psl2r(a, b, c, d, z1)
        w2 = mobius_psl2r(a, b, c, d, z2)
        assert abs(hyp_dist_H(w1, w2) - d0) < 1e-12
    # Vertical axis and unit semicircle special formulas
    for lam in [1.05, 1.5, 2.0, 5.0, 12.0]:
        assert abs(hyp_dist_H(1j * lam, 1j) - math.log(lam)) < 1e-13
    for theta in [0.1, 0.4, 0.8, 1.2, 1.5]:
        d_cd = hyp_dist_H(1j, cmath.exp(1j * theta))
        assert abs(math.cosh(d_cd) - 1.0 / math.sin(theta)) < 1e-12
        assert abs(math.sinh(d_cd) - math.cos(theta) / math.sin(theta)) < 1e-12
    print("  PSL(2,R) + reflection invariance and axis/semicircle formulas verified.")

    print("\n=== 2. Lambert Quadrilateral Construction, Proof Steps & Trig Identities ===")
    test_pairs = [
        (1.01, 1.50),   # nearly Euclidean tiny rectangle
        (1.20, 1.00),
        (1.50, 0.80),
        (2.00, 0.70),
        (2.50, 1.00),
        (3.00, 1.10),
        (5.00, 1.25),
        (10.0, 1.40),
        (2.00, math.acos(0.7999)),  # near-ideal A (x very close to lam; 2*2/(4+1) = 0.8)
    ]
    # Add 50 random valid (lam, theta) pairs
    while len(test_pairs) < 59:
        lam = math.exp(rng.uniform(0.05, 2.5))
        max_cos = 2.0 * lam / (lam * lam + 1.0)
        cos_t = rng.uniform(0.02 * max_cos, 0.995 * max_cos)
        theta = math.acos(cos_t)
        test_pairs.append((lam, theta))

    min_ratio = float("inf")
    max_ratio = 0.0
    max_trig_err = 0.0
    max_arc_err = 0.0

    for idx, (lam, theta) in enumerate(test_pairs):
        A, B, C, D, sec_t, tan_t = build_lambert(lam, theta)
        x, y = A.real, A.imag

        # (a) Geometric membership and right-half-plane containment
        assert x > 0 and y > 0
        assert sec_t - tan_t > 0  # entire semicircle DA lies in Re(z) > 0
        assert abs(abs(A) - lam) < 1e-13
        assert abs(abs(A - sec_t) - tan_t) < 1e-12
        assert abs(abs(D - sec_t) - tan_t) < 1e-12

        # (b) Orthogonality at B, C, D (Euclidean dot products of tangent vectors)
        # At C=i: tangent to BC is (0,1), tangent to |z|=1 is (-sin(pi/2), cos(pi/2)) = (-1,0)
        assert abs(dot2(1j, -1.0 + 0j)) < 1e-15
        # At B=i*lam: tangent to BC is (0,1), tangent to |z|=lam is (-1,0)
        assert abs(dot2(1j, -1.0 + 0j)) < 1e-15
        # At D=exp(i*theta): radii from 0 and sec_t are orthogonal
        assert abs(dot2(D, D - sec_t)) < 1e-13

        # (c) Acute interior angle phi = angle BAD at A
        # Tangent to BA (|z|=lam) pointing from A towards B (increasing arg, i.e. +i*A)
        t_AB = 1j * A / abs(A)
        # Tangent to DA (|z - sec_t| = tan_t) pointing from A towards D:
        # Since A has larger Im or smaller/larger Re? Check angle around centre sec_t:
        # At D: D - sec_t = cos(theta) - sec(theta) + i*sin(theta) = -sin(theta)*tan(theta) + i*sin(theta)
        # angle_D in (pi/2, pi), angle_A: check which direction points towards D
        phi_A_circle = math.atan2(A.imag, A.real - sec_t)
        phi_D_circle = math.atan2(D.imag, D.real - sec_t)
        # Verify A is strictly further counterclockwise or clockwise from D along semicircle:
        # At D, |z|=1; at A, |z|=lam > 1. As phi decreases from pi toward 0 along |z-sec_t|=tan_t,
        # |z|^2 = sec_t^2 + tan_t^2 + 2*sec_t*tan_t*cos(phi) increases!
        # Wait: as phi decreases from phi_D toward 0, cos(phi) increases, so |z| increases!
        assert 0.0 < phi_A_circle < phi_D_circle < math.pi
        # So moving from A towards D increases phi along the circle around sec_t: tangent is +i*(A - sec_t)
        t_AD = 1j * (A - sec_t) / abs(A - sec_t)
        cos_angle_A = dot2(t_AB, t_AD)
        assert 0.0 < cos_angle_A < 1.0, f"Angle at A not acute: cos={cos_angle_A}"

        # (d) Verify every algebraic step in the proof
        num_exact = abs(A - D) ** 2
        den_exact = abs(A - D.conjugate()) ** 2
        num_formula = math.sin(theta) * ((lam * lam + 1.0) * math.sin(theta) - 2.0 * y)
        den_formula = math.sin(theta) * ((lam * lam + 1.0) * math.sin(theta) + 2.0 * y)
        assert abs(num_exact - num_formula) / max(1.0, num_exact) < 1e-12
        assert abs(den_exact - den_formula) / max(1.0, den_exact) < 1e-12

        mod2_AD = num_exact / den_exact
        mod2_AD_formula = ((lam * lam + 1.0) * math.sin(theta) - 2.0 * y) / (
            (lam * lam + 1.0) * math.sin(theta) + 2.0 * y
        )
        assert abs(mod2_AD - mod2_AD_formula) < 1e-12

        mod2_BC = ((lam - 1.0) / (lam + 1.0)) ** 2
        mod2_BC_formula = ((lam * lam + 1.0) - 2.0 * lam) / ((lam * lam + 1.0) + 2.0 * lam)
        assert abs(mod2_BC - mod2_BC_formula) < 1e-13

        # Key inequality identity: y^2 - lam^2*sin^2(theta) = -((lam^2-1)^2/4)*cos^2(theta) < 0
        diff_y2 = y * y - (lam * math.sin(theta)) ** 2
        diff_formula = -0.25 * ((lam * lam - 1.0) ** 2) * (math.cos(theta) ** 2)
        assert abs(diff_y2 - diff_formula) / max(1.0, abs(diff_formula)) < 1e-12
        assert diff_y2 < 0.0
        assert y < lam * math.sin(theta)
        assert mod2_AD > mod2_BC

        # Hyperbolic side lengths
        d_AD = hyp_dist_H(A, D)
        d_BC = hyp_dist_H(B, C)
        d_CD = hyp_dist_H(C, D)
        d_AB = hyp_dist_H(A, B)
        assert d_AD > d_BC

        # (e) Exact hyperbolic Lambert quadrilateral trigonometry cross-checks
        e1 = abs(math.tanh(d_AD) - math.tanh(d_BC) * math.cosh(d_CD))
        e2 = abs(math.sinh(d_AD) - math.sinh(d_BC) * math.cosh(d_AB)) / math.sinh(d_AD)
        e3 = abs(math.sinh(d_AB) - math.sinh(d_CD) * math.cosh(d_AD)) / math.sinh(d_AB)
        e4 = abs(cos_angle_A - math.sinh(d_BC) * math.sinh(d_CD))
        e5 = abs(cos_angle_A - math.tanh(d_AB) * math.tanh(d_AD))
        max_trig_err = max(max_trig_err, e1, e2, e3, e4, e5)
        assert max(e1, e2, e3, e4, e5) < 1e-10

        # Confirm strictly sinh(AD) > sinh(BC)*cosh(CD) (since AB > CD > 0)
        assert d_AB > d_CD
        assert math.sinh(d_AD) > math.sinh(d_BC) * math.cosh(d_CD)

        # (f) Independent arc-length integration along geodesic DA (on first 9 deterministic cases)
        if idx < 9:
            arc_AD = simpson_geodesic_arc_length(sec_t, tan_t, phi_A_circle, phi_D_circle, n=4000)
            arc_err = abs(arc_AD - d_AD) / d_AD
            max_arc_err = max(max_arc_err, arc_err)
            assert arc_err < 1e-8
            print(
                f"  case {idx+1}: lam={lam:5.2f}, theta={theta:6.4f} -> "
                f"rho(BC)={d_BC:.6f}, rho(AD)={d_AD:.6f} (ratio={d_AD/d_BC:.6f}), "
                f"angle_A={math.degrees(math.acos(cos_angle_A)):6.2f} deg, arc_err={arc_err:.2e}"
            )

        ratio = d_AD / d_BC
        min_ratio = min(min_ratio, ratio)
        max_ratio = max(max_ratio, ratio)

    print(f"  Verified {len(test_pairs)} Lambert quadrilaterals (ratio AD/BC in [{min_ratio:.6f}, {max_ratio:.6f}]).")
    print(f"  Max Lambert trig identity error: {max_trig_err:.2e}")
    print(f"  Max geodesic arc-length integral error: {max_arc_err:.2e}")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
