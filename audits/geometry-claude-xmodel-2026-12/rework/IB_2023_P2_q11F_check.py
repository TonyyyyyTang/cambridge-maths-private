"""Verification script for IB/2023/P2/q11F (blind rework).

Checks:
1. First/second fundamental forms and Gaussian curvature formula for graphs z = f(u, v)
   against numerical derivatives on a sphere and a general non-trivial cubic surface.
2. Invariance of I, II, K under rigid motions in SE(3).
3. K = 0 along the tangency curve for two surfaces tangent to z = 0 and lying in z >= 0:
   (a) Lower half of a torus resting on z = 0 (circular tangency curve).
   (b) Graph z = (u^2 - v)^2 (parabolic tangency curve).
4. Counterexamples confirming necessity of hypotheses:
   (a) z = u^2 - v^2 along u = v has f(gamma)=0 and w^T H_f w = 0, yet K = -4 != 0
       (neither H_f >= 0 nor grad f = 0 along gamma).
   (b) z = u^2 + v^2 tangent at a single point (0,0,0) has K = 4 != 0.
"""

import math
import random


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


def scale(c, a):
    return (c * a[0], c * a[1], c * a[2])


def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def numeric_fundamental_forms(sigma, u, v, h=1e-4):
    """Compute E, F, G, L, M, N, K directly from sigma via central differences."""
    su = scale(0.5 / h, sub(sigma(u + h, v), sigma(u - h, v)))
    sv = scale(0.5 / h, sub(sigma(u, v + h), sigma(u, v - h)))
    suu = scale(1.0 / (h * h), sub(add(sigma(u + h, v), sigma(u - h, v)), scale(2.0, sigma(u, v))))
    svv = scale(1.0 / (h * h), sub(add(sigma(u, v + h), sigma(u, v - h)), scale(2.0, sigma(u, v))))
    suv = scale(
        0.25 / (h * h),
        add(
            sub(sigma(u + h, v + h), sigma(u + h, v - h)),
            sub(sigma(u - h, v - h), sigma(u - h, v + h)),
        ),
    )

    E = dot(su, su)
    F = dot(su, sv)
    G = dot(sv, sv)
    n_vec = cross(su, sv)
    n = scale(1.0 / norm(n_vec), n_vec)
    L = dot(suu, n)
    M = dot(suv, n)
    N = dot(svv, n)
    K = (L * N - M * M) / (E * G - F * F)
    return E, F, G, L, M, N, K


def graph_formulas(fu, fv, fuu, fuv, fvv):
    """Derived closed-form expressions for I, II, K of z = f(u, v)."""
    E = 1.0 + fu * fu
    F = fu * fv
    G = 1.0 + fv * fv
    denom = math.sqrt(1.0 + fu * fu + fv * fv)
    L = fuu / denom
    M = fuv / denom
    N = fvv / denom
    K = (fuu * fvv - fuv * fuv) / ((1.0 + fu * fu + fv * fv) ** 2)
    return E, F, G, L, M, N, K


def test_sphere():
    R = 2.5

    def f(u, v):
        return math.sqrt(R * R - u * u - v * v)

    def sigma(u, v):
        return (u, v, f(u, v))

    max_err = 0.0
    for u, v in [(0.0, 0.0), (0.7, -0.4), (-1.1, 0.9), (1.3, 1.2)]:
        z = f(u, v)
        fu, fv = -u / z, -v / z
        fuu = -(R * R - v * v) / (z ** 3)
        fvv = -(R * R - u * u) / (z ** 3)
        fuv = -(u * v) / (z ** 3)
        exact = graph_formulas(fu, fv, fuu, fuv, fvv)
        num = numeric_fundamental_forms(sigma, u, v)
        for a, b in zip(exact, num):
            max_err = max(max_err, abs(a - b))
        assert abs(exact[6] - 1.0 / (R * R)) < 1e-12
    assert max_err < 1e-6
    print(f"[PASS] Sphere (R={R}): K == 1/R^2 = {1.0/(R*R):.6f}, max form/K diff = {max_err:.2e}")


def test_general_cubic_and_rigid_motion():
    def f(u, v):
        return u ** 3 - 3.0 * u * v * v + 0.5 * u * u * v - 0.3 * v ** 3 + 0.4 * u - 0.2 * v

    def derivs(u, v):
        fu = 3.0 * u * u - 3.0 * v * v + u * v + 0.4
        fv = -6.0 * u * v + 0.5 * u * u - 0.9 * v * v - 0.2
        fuu = 6.0 * u + v
        fuv = -6.0 * v + u
        fvv = -6.0 * u - 1.8 * v
        return fu, fv, fuu, fuv, fvv

    def sigma(u, v):
        return (u, v, f(u, v))

    # Build a random proper rotation A in SO(3) via Gram-Schmidt + translation b
    rng = random.Random(202311)
    cols = [[rng.gauss(0, 1) for _ in range(3)] for _ in range(3)]
    q0 = scale(1.0 / norm(cols[0]), cols[0])
    c1 = sub(cols[1], scale(dot(cols[1], q0), q0))
    q1 = scale(1.0 / norm(c1), c1)
    q2 = cross(q0, q1)  # guarantees det = +1
    b = (1.7, -2.3, 0.9)

    def apply_rigid(p):
        return add(
            (
                q0[0] * p[0] + q1[0] * p[1] + q2[0] * p[2],
                q0[1] * p[0] + q1[1] * p[1] + q2[1] * p[2],
                q0[2] * p[0] + q1[2] * p[1] + q2[2] * p[2],
            ),
            b,
        )

    def sigma_rot(u, v):
        return apply_rigid(sigma(u, v))

    max_err_formula = 0.0
    max_err_rigid = 0.0
    for u, v in [(0.2, -0.5), (-0.7, 0.8), (1.1, 0.3), (-0.4, -0.9)]:
        exact = graph_formulas(*derivs(u, v))
        num = numeric_fundamental_forms(sigma, u, v)
        num_rot = numeric_fundamental_forms(sigma_rot, u, v)
        for a, c in zip(exact, num):
            max_err_formula = max(max_err_formula, abs(a - c))
        for a, c in zip(exact, num_rot):
            max_err_rigid = max(max_err_rigid, abs(a - c))
    assert max_err_formula < 1e-6
    assert max_err_rigid < 1e-6
    print(
        f"[PASS] General cubic graph & SE(3) invariance: "
        f"formula err = {max_err_formula:.2e}, rigid-motion err = {max_err_rigid:.2e}"
    )


def test_torus_on_plane():
    # Lower half of torus: (sqrt(u^2+v^2) - R)^2 + (z - r)^2 = r^2
    # Tangency curve: circle rho = R, z = 0; surface lies in z >= 0.
    R, r = 3.0, 1.0

    def f(u, v):
        rho = math.hypot(u, v)
        return r - math.sqrt(r * r - (rho - R) ** 2)

    def sigma(u, v):
        return (u, v, f(u, v))

    max_K_on_gamma = 0.0
    for k in range(12):
        t = 2.0 * math.pi * k / 12.0
        u, v = R * math.cos(t), R * math.sin(t)
        assert abs(f(u, v)) < 1e-15
        _, _, _, _, _, _, K = numeric_fundamental_forms(sigma, u, v, h=1e-4)
        max_K_on_gamma = max(max_K_on_gamma, abs(K))
    assert max_K_on_gamma < 1e-7

    # Also verify K > 0 outside (rho > R) and K < 0 inside (rho < R)
    _, _, _, _, _, _, K_out = numeric_fundamental_forms(sigma, R + 0.4, 0.0, h=1e-4)
    _, _, _, _, _, _, K_in = numeric_fundamental_forms(sigma, R - 0.4, 0.0, h=1e-4)
    # Exact torus curvature: K = cos(theta) / (r * (R + r * cos(theta))), cos(theta) = (rho - R)/r
    K_out_exact = (0.4 / r) / (r * (R + 0.4))
    K_in_exact = (-0.4 / r) / (r * (R - 0.4))
    assert abs(K_out - K_out_exact) < 1e-6 and K_out > 0
    assert abs(K_in - K_in_exact) < 1e-6 and K_in < 0
    print(
        f"[PASS] Torus resting on z=0 (R={R}, r={r}): "
        f"max |K| on gamma = {max_K_on_gamma:.2e}, K_out = {K_out:.6f} > 0, K_in = {K_in:.6f} < 0"
    )


def test_parabolic_tangency():
    # f(u, v) = (u^2 - v)^2 >= 0, tangent to z = 0 along parabola gamma(t) = (t, t^2, 0).
    def derivs(u, v):
        g = u * u - v
        fu = 4.0 * u * g
        fv = -2.0 * g
        fuu = 12.0 * u * u - 4.0 * v
        fuv = -4.0 * u
        fvv = 2.0
        return fu, fv, fuu, fuv, fvv

    max_K = 0.0
    max_Hw = 0.0
    for t in [-2.0, -0.7, 0.0, 0.5, 1.8]:
        u, v = t, t * t
        fu, fv, fuu, fuv, fvv = derivs(u, v)
        assert abs(fu) < 1e-15 and abs(fv) < 1e-15
        # Tangent vector to gamma: w = (1, 2t)
        w = (1.0, 2.0 * t)
        Hw0 = fuu * w[0] + fuv * w[1]
        Hw1 = fuv * w[0] + fvv * w[1]
        max_Hw = max(max_Hw, abs(Hw0), abs(Hw1))
        _, _, _, _, _, _, K = graph_formulas(fu, fv, fuu, fuv, fvv)
        max_K = max(max_K, abs(K))
    assert max_Hw < 1e-14 and max_K < 1e-14
    print(
        f"[PASS] Parabolic tangency z = (u^2 - v)^2: "
        f"max |H_f * gamma'| = {max_Hw:.2e}, max |K| on gamma = {max_K:.2e}"
    )


def test_counterexamples():
    # 1. Saddle z = u^2 - v^2 along line u = v: f(t,t)=0, grad f(0,0)=0, w^T H_f w = 0, K = -4 != 0
    fu, fv, fuu, fuv, fvv = 0.0, 0.0, 2.0, 0.0, -2.0
    w = (1.0, 1.0)
    wHw = fuu * w[0] ** 2 + 2 * fuv * w[0] * w[1] + fvv * w[1] ** 2
    K_saddle = graph_formulas(fu, fv, fuu, fuv, fvv)[6]
    assert abs(wHw) < 1e-15 and abs(K_saddle - (-4.0)) < 1e-15

    # 2. Paraboloid z = u^2 + v^2: f >= 0, tangent at isolated point (0,0,0), K = 4 != 0
    K_parab = graph_formulas(0.0, 0.0, 2.0, 0.0, 2.0)[6]
    assert abs(K_parab - 4.0) < 1e-15
    print(
        f"[PASS] Counterexamples: saddle (w^T H w = {wHw:.1f}, K = {K_saddle:.1f}); "
        f"isolated tangency paraboloid (K = {K_parab:.1f})"
    )


if __name__ == "__main__":
    test_sphere()
    test_general_cubic_and_rigid_motion()
    test_torus_on_plane()
    test_parabolic_tangency()
    test_counterexamples()
    print("ALL CHECKS PASSED")
