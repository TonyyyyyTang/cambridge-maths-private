#!/usr/bin/env python3
"""Independent pure-Python verification for IB/2005/P2/q12A (Length, Energy, Hyperbolic Geodesics)."""

import math


def simpson(f, a, b, n=2000):
    """Composite Simpson's rule on [a, b]."""
    assert n % 2 == 0
    h = (b - a) / n
    total = f(a) + f(b)
    for k in range(1, n):
        t = a + k * h
        total += (4.0 if k % 2 == 1 else 2.0) * f(t)
    return total * h / 3.0


def speed_sq(metric_fn, curve_fn, deriv_fn, t):
    x, y = curve_fn(t)
    dx, dy = deriv_fn(t)
    g11, g12, g22 = metric_fn(x, y)
    val = g11 * dx * dx + 2.0 * g12 * dx * dy + g22 * dy * dy
    assert val >= -1e-15
    return max(0.0, val)


def length_and_energy(metric_fn, curve_fn, deriv_fn, n=2000):
    L = simpson(lambda t: math.sqrt(speed_sq(metric_fn, curve_fn, deriv_fn, t)), 0.0, 1.0, n)
    E = simpson(lambda t: speed_sq(metric_fn, curve_fn, deriv_fn, t), 0.0, 1.0, n)
    return L, E


# Metrics on open subsets of R^2
def metric_euclid(x, y):
    return (1.0, 0.0, 1.0)


def metric_uhp(x, y):
    assert y > 0.0
    inv = 1.0 / (y * y)
    return (inv, 0.0, inv)


def metric_poincare_disc(x, y):
    r2 = x * x + y * y
    assert r2 < 1.0
    factor = 4.0 / ((1.0 - r2) ** 2)
    return (factor, 0.0, factor)


def metric_general(x, y):
    return (2.0 + x * x, 0.5 * math.sin(x * y), 3.0 + y * y)


def verify_part1_cauchy_schwarz():
    print("[CHECK] Part 1: length(gamma)^2 <= energy(gamma) and equality iff constant speed")

    # 1. Non-constant speed curves across 4 metrics
    non_const_cases = [
        (
            "Euclidean non-constant",
            metric_euclid,
            lambda t: (t * t, t * t * t),
            lambda t: (2.0 * t, 3.0 * t * t),
        ),
        (
            "Hyperbolic UHP non-constant",
            metric_uhp,
            lambda t: (0.4 * math.sin(math.pi * t), 1.0 + 3.0 * t),
            lambda t: (0.4 * math.pi * math.cos(math.pi * t), 3.0),
        ),
        (
            "Poincare disc non-constant",
            metric_poincare_disc,
            lambda t: (0.5 * t, 0.3 * t * t),
            lambda t: (0.5, 0.6 * t),
        ),
        (
            "General non-diagonal metric",
            metric_general,
            lambda t: (math.cos(t), 0.5 + math.sin(2.0 * t)),
            lambda t: (-math.sin(t), 2.0 * math.cos(2.0 * t)),
        ),
    ]
    for name, metric, curve, deriv in non_const_cases:
        L, E = length_and_energy(metric, curve, deriv)
        var_int = simpson(
            lambda t: (math.sqrt(speed_sq(metric, curve, deriv, t)) - L) ** 2,
            0.0,
            1.0,
            2000,
        )
        diff = E - L * L
        assert diff > 1e-4, f"{name}: expected strict inequality, got diff={diff}"
        assert abs(diff - var_int) < 1e-11, f"{name}: variance identity mismatch"
        print(f"  {name}: L^2={L*L:.8f} < E={E:.8f}, |E-L^2 - int(||g'||-L)^2|={abs(diff-var_int):.2e}")

    # 2. Constant-speed curves (including zero speed)
    y0, y1 = 1.5, 6.0
    k = math.log(y1 / y0)
    const_cases = [
        (
            "Constant curve (zero speed)",
            metric_general,
            lambda t: (0.3, 0.7),
            lambda t: (0.0, 0.0),
        ),
        (
            "Euclidean unit-speed circle arc",
            metric_euclid,
            lambda t: (math.cos(2.0 * t), math.sin(2.0 * t)),
            lambda t: (-2.0 * math.sin(2.0 * t), 2.0 * math.cos(2.0 * t)),
        ),
        (
            "Hyperbolic UHP constant-speed vertical geodesic",
            metric_uhp,
            lambda t: (0.0, y0 * math.exp(k * t)),
            lambda t: (0.0, k * y0 * math.exp(k * t)),
        ),
    ]
    for name, metric, curve, deriv in const_cases:
        L, E = length_and_energy(metric, curve, deriv)
        err = abs(E - L * L)
        assert err < 1e-12, f"{name}: expected equality, got err={err}"
        print(f"  {name}: L^2={L*L:.8f}, E={E:.8f}, |E-L^2|={err:.2e}")

    print("[PASS] Part 1 verified.")


def verify_part2_length_minimizers():
    print("[CHECK] Part 2: Hyperbolic length minimization between P=i*y0 and Q=i*y1")
    endpoint_pairs = [
        ("y0 < y1", 1.0, 4.0),
        ("y0 > y1", 5.0, 1.2),
        ("y0 == y1", 2.5, 2.5),
    ]

    for label, y0, y1 in endpoint_pairs:
        min_len = abs(math.log(y1 / y0))
        k = math.log(y1 / y0)

        # (a) Strictly monotonic / constant vertical curves
        monotonic_curves = [
            (
                "linear v(t)",
                lambda t, y0=y0, y1=y1: (0.0, y0 + (y1 - y0) * t),
                lambda t, y0=y0, y1=y1: (0.0, y1 - y0),
            ),
            (
                "exponential v(t)=y0*(y1/y0)^t",
                lambda t, y0=y0, k=k: (0.0, y0 * math.exp(k * t)),
                lambda t, y0=y0, k=k: (0.0, k * y0 * math.exp(k * t)),
            ),
            (
                "weakly monotonic cubic (v'=0 at endpoints)",
                lambda t, y0=y0, y1=y1: (0.0, y0 + (y1 - y0) * (3 * t * t - 2 * t * t * t)),
                lambda t, y0=y0, y1=y1: (0.0, (y1 - y0) * (6 * t - 6 * t * t)),
            ),
            (
                "weakly monotonic inflection (v'=0 at t=1/2)",
                lambda t, y0=y0, y1=y1: (0.0, y0 + (y1 - y0) * (0.5 + 4.0 * ((t - 0.5) ** 3))),
                lambda t, y0=y0, y1=y1: (0.0, (y1 - y0) * 12.0 * ((t - 0.5) ** 2)),
            ),
        ]

        for cname, curve, deriv in monotonic_curves:
            # Verify endpoints
            assert abs(curve(0.0)[0]) < 1e-15 and abs(curve(0.0)[1] - y0) < 1e-15
            assert abs(curve(1.0)[0]) < 1e-15 and abs(curve(1.0)[1] - y1) < 1e-15
            L, _ = length_and_energy(metric_uhp, curve, deriv, n=4000)
            assert abs(L - min_len) < 1e-11, f"{label} / {cname}: L={L} != {min_len}"

        # (b) Perturbation with nonzero u(t) => strictly longer
        eps_u = 0.25
        L_u, _ = length_and_energy(
            metric_uhp,
            lambda t: (eps_u * math.sin(math.pi * t), y0 + (y1 - y0) * t),
            lambda t: (eps_u * math.pi * math.cos(math.pi * t), y1 - y0),
            n=4000,
        )
        assert L_u > min_len + 1e-3, f"{label}: nonzero u perturbation not strictly longer"

        # (c) Vertical curve with non-monotonic v(t) => strictly longer
        # Choose amplitude and frequency so v(t) stays > 0 while v'(t) clearly changes sign
        amp = 0.4 * min(y0, y1)
        freq = 4.0 * math.pi
        v_nm = lambda t, y0=y0, y1=y1, amp=amp, freq=freq: y0 + (y1 - y0) * t + amp * math.sin(freq * t)
        dv_nm = lambda t, y0=y0, y1=y1, amp=amp, freq=freq: (y1 - y0) + amp * freq * math.cos(freq * t)
        dv_samples = [dv_nm(i / 200.0) for i in range(201)]
        assert min(dv_samples) < -0.5 and max(dv_samples) > 0.5, f"{label}: curve not genuinely non-monotonic"
        L_nm, _ = length_and_energy(
            metric_uhp,
            lambda t, v_nm=v_nm: (0.0, v_nm(t)),
            lambda t, dv_nm=dv_nm: (0.0, dv_nm(t)),
            n=4000,
        )
        assert L_nm > min_len + 0.1, f"{label}: non-monotonic v not strictly longer ({L_nm} vs {min_len})"

        print(
            f"  {label} (y0={y0}, y1={y1}): exact min={min_len:.8f}, "
            f"4 monotonic curves match (<1e-11), u!=0 gives {L_u:.8f}, non-monotonic v gives {L_nm:.8f}"
        )

    print("[PASS] Part 2 verified.")


def verify_part3_euler_lagrange_energy():
    print("[CHECK] Part 3: Energy stationarity, Euler-Lagrange equations, and constant v'/v")

    for y0, y1 in [(1.0, 4.0), (5.0, 1.2), (2.5, 2.5)]:
        k = math.log(y1 / y0)

        def u_star(t):
            return 0.0

        def v_star(t):
            return y0 * math.exp(k * t)

        def du_star(t):
            return 0.0

        def dv_star(t):
            return k * y0 * math.exp(k * t)

        def ddv_star(t):
            return k * k * y0 * math.exp(k * t)

        # 1. Check Euler-Lagrange equations and Beltrami first integral along gamma_star
        max_el_v = 0.0
        max_beltrami_err = 0.0
        for i in range(101):
            t = i / 100.0
            v = v_star(t)
            dv = dv_star(t)
            ddv = ddv_star(t)
            # v-EL residual: d/dt(2 v'/v^2) - (-2 (v')^2 / v^3) = 2 v''/v^2 - 2 (v')^2 / v^3
            el_v = (2.0 * ddv) / (v * v) - (2.0 * dv * dv) / (v * v * v)
            max_el_v = max(max_el_v, abs(el_v))
            # Beltrami: L = (v'/v)^2 = k^2
            max_beltrami_err = max(max_beltrami_err, abs((dv / v) ** 2 - k * k))
        assert max_el_v < 1e-13
        assert max_beltrami_err < 1e-13

        # 2. Check L^2 = E = k^2
        L_star, E_star = length_and_energy(
            metric_uhp,
            lambda t: (u_star(t), v_star(t)),
            lambda t: (du_star(t), dv_star(t)),
            n=2000,
        )
        assert abs(L_star - abs(k)) < 1e-12
        assert abs(E_star - k * k) < 1e-12

        # 3. Check first variation vanishes and second variation is positive under proper variations
        variations = [
            (lambda t: math.sin(math.pi * t), lambda t: math.pi * math.cos(math.pi * t),
             lambda t: 0.0, lambda t: 0.0),
            (lambda t: 0.0, lambda t: 0.0,
             lambda t: math.sin(math.pi * t), lambda t: math.pi * math.cos(math.pi * t)),
            (lambda t: t * (1.0 - t) * (1.0 + t), lambda t: 1.0 - 3.0 * t * t,
             lambda t: math.sin(2.0 * math.pi * t), lambda t: 2.0 * math.pi * math.cos(2.0 * math.pi * t)),
        ]
        s_small = 1e-5
        max_first_var_fd = 0.0
        max_first_var_exact = 0.0
        for eta, deta, zeta, dzeta in variations:
            def E_of_s(s):
                _, E_val = length_and_energy(
                    metric_uhp,
                    lambda t: (u_star(t) + s * eta(t), v_star(t) + s * zeta(t)),
                    lambda t: (du_star(t) + s * deta(t), dv_star(t) + s * dzeta(t)),
                    n=2000,
                )
                return E_val

            # Exact first-variation integral dE/ds|_{s=0} before integration by parts
            dE_exact = simpson(
                lambda t: (
                    2.0 * (du_star(t) * deta(t) + dv_star(t) * dzeta(t)) / (v_star(t) ** 2)
                    - 2.0 * (du_star(t) ** 2 + dv_star(t) ** 2) * zeta(t) / (v_star(t) ** 3)
                ),
                0.0,
                1.0,
                2000,
            )
            max_first_var_exact = max(max_first_var_exact, abs(dE_exact))

            Ep = E_of_s(s_small)
            Em = E_of_s(-s_small)
            dE_ds = (Ep - Em) / (2.0 * s_small)
            max_first_var_fd = max(max_first_var_fd, abs(dE_ds))
            assert Ep > E_star and Em > E_star, "Energy should strictly increase under non-trivial variation"

        assert max_first_var_exact < 1e-12, f"exact first variation too large: {max_first_var_exact}"
        assert max_first_var_fd < 1e-8, f"FD first variation too large: {max_first_var_fd}"
        print(
            f"  (y0={y0}, y1={y1}): k={k:.6f}, E*=L*^2={E_star:.8f}, "
            f"max|EL_v|={max_el_v:.2e}, max|dE/ds exact|={max_first_var_exact:.2e}, max|dE/ds FD|={max_first_var_fd:.2e}"
        )

    # 4. Verify a length-minimizing but non-constant-(v'/v) curve is NOT stationary for energy
    y0, y1 = 1.0, 4.0
    zeta = lambda t: math.sin(math.pi * t)
    dzeta = lambda t: math.pi * math.cos(math.pi * t)
    v_lin = lambda t: y0 + (y1 - y0) * t
    dv_lin = lambda t: y1 - y0
    s_small = 1e-5

    def E_lin(s):
        _, E_val = length_and_energy(
            metric_uhp,
            lambda t: (0.0, v_lin(t) + s * zeta(t)),
            lambda t: (0.0, dv_lin(t) + s * dzeta(t)),
            n=2000,
        )
        return E_val

    L_lin, E0_lin = length_and_energy(
        metric_uhp, lambda t: (0.0, v_lin(t)), lambda t: (0.0, dv_lin(t)), n=2000
    )
    dE_num = (E_lin(s_small) - E_lin(-s_small)) / (2.0 * s_small)
    # Theoretical first variation from EL integration by parts:
    # int_0^1 (dL/dv - d/dt(dL/dv')) zeta dt = int_0^1 (2*(dv)^2/v^3 - 2*ddv/v^2) zeta dt
    # For linear v, ddv = 0, so EL residual is +2*(dv)^2 / v^3!
    # Wait: let's check sign carefully:
    # dL/dv = -2*(dv)^2/v^3; d/dt(2*dv/v^2) = 2*ddv/v^2 - 4*(dv)^2/v^3
    # dL/dv - d/dt(dL/dv') = +2*(dv)^2/v^3 - 2*ddv/v^2.
    dE_theory = simpson(lambda t: (2.0 * (dv_lin(t) ** 2) / (v_lin(t) ** 3)) * zeta(t), 0.0, 1.0, 2000)
    assert abs(L_lin - math.log(4.0)) < 1e-12
    assert E0_lin > math.log(4.0) ** 2 + 0.1
    assert abs(dE_num) > 0.5
    assert abs(dE_num - dE_theory) < 1e-9
    print(
        f"  Non-stationary length-minimizer (linear v from 1 to 4): L={L_lin:.6f}, E={E0_lin:.6f} > L^2={L_lin**2:.6f}, "
        f"dE/ds={dE_num:.8f} (EL theory={dE_theory:.8f}, err={abs(dE_num-dE_theory):.2e})"
    )

    print("[PASS] Part 3 verified.")


if __name__ == "__main__":
    verify_part1_cauchy_schwarz()
    verify_part2_length_minimizers()
    verify_part3_euler_lagrange_energy()
