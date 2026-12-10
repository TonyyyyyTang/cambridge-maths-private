#!/usr/bin/env python3
"""Independent verification script for IB/2019/P1/q13F."""

import cmath
import math


def simpson(func, a: float, b: float, n: int):
    """Composite Simpson's rule on [a, b] with even integer n."""
    assert n % 2 == 0 and n > 0
    h = (b - a) / n
    s = func(a) + func(b)
    for k in range(1, n):
        s += (4.0 if k % 2 == 1 else 2.0) * func(a + k * h)
    return s * h / 3.0


def F(z: complex) -> complex:
    return (z ** 3) * cmath.exp(1j * z) / ((1.0 + z * z) ** 2)


def cauchy_residue(func, z0: complex, r: float = 1e-3, steps: int = 1024) -> complex:
    total = 0j
    for k in range(steps):
        theta = 2.0 * math.pi * k / steps
        z = z0 + r * cmath.exp(1j * theta)
        dz_dtheta = 1j * r * cmath.exp(1j * theta)
        total += func(z) * dz_dtheta
    return total / (steps * 1j)


def main() -> None:
    print("=== IB/2019/P1/q13F Verification ===")

    # 1. Jordan's inequality sin(theta) >= (2/pi)*theta on [0, pi/2]
    for k in range(1001):
        theta = 0.5 * math.pi * k / 1000.0
        assert math.sin(theta) >= (2.0 / math.pi) * theta - 1e-15
    print("[PASS] Jordan's inequality sin(theta) >= (2/pi)*theta verified on [0, pi/2]")

    # 2. Jordan's lemma bound on upper semicircle C_R for f(z) = z^3 / (1 + z^2)^2, lambda = 1
    # Choose R = 2*pi, 10*pi, 40*pi (peaks of |cos R|/R) to verify envelope decay
    prev_arc = None
    for R in [2.0 * math.pi, 10.0 * math.pi, 40.0 * math.pi]:
        arc_int = simpson(
            lambda t, R=R: F(R * cmath.exp(1j * t)) * (1j * R * cmath.exp(1j * t)),
            0.0, math.pi, 8000,
        )
        m_bound = (R ** 3) / ((R * R - 1.0) ** 2)
        jordan_bound = math.pi * m_bound * (1.0 - math.exp(-R))
        assert abs(arc_int) <= jordan_bound + 1e-12
        if prev_arc is not None:
            assert abs(arc_int) < prev_arc
        prev_arc = abs(arc_int)
        print(f"       R={R:4.1f}: |int_{{C_R}} F(z) dz| = {abs(arc_int):.6e} <= Jordan bound {jordan_bound:.6e}")
    print("[PASS] Jordan's lemma estimate holds and arc integral decays to 0 as R -> inf")

    # 3. Pole-of-order-k residue formula test: g(z) = exp(c*z) at a = 0.5 + 0.7j
    a = 0.5 + 0.7j
    c = 1.3 - 0.6j
    for k in [1, 2, 3, 4]:
        # g^{(k-1)}(a) / (k-1)! = c^{k-1} * exp(c*a) / (k-1)!
        expected_res = (c ** (k - 1)) * cmath.exp(c * a) / math.factorial(k - 1)
        num_res = cauchy_residue(lambda z, k=k: cmath.exp(c * z) / ((z - a) ** k), a, r=0.1, steps=1024)
        assert abs(num_res - expected_res) < 1e-11, f"k={k}: {num_res} vs {expected_res}"
    print("[PASS] Residue formula g^{(k-1)}(a)/(k-1)! verified for k = 1, 2, 3, 4 (< 1e-11)")

    # 4. Residue of F(z) = z^3 exp(iz) / (1+z^2)^2 at z = i is 1 / (4*e)
    exact_res = 1.0 / (4.0 * math.e)
    num_res_i = cauchy_residue(F, 1j, r=0.05, steps=1024)
    assert abs(num_res_i - exact_res) < 1e-12, f"Res at i = {num_res_i} vs {exact_res}"
    print(f"[PASS] Res_{{z=i}} F(z) = {num_res_i.real:.12f} + {num_res_i.imag:.2e}i (exact 1/(4e) = {exact_res:.12f})")

    # 5. Closed contour Gamma_R = [-R, R] U C_R matches 2*pi*i * Res = i*pi/(2e)
    expected_contour = 1j * math.pi / (2.0 * math.e)
    for R in [5.0, 15.0]:
        real_seg = simpson(lambda x: F(complex(x)), -R, R, 4000)
        arc_seg = simpson(lambda t, R=R: F(R * cmath.exp(1j * t)) * (1j * R * cmath.exp(1j * t)), 0.0, math.pi, 4000)
        total = real_seg + arc_seg
        assert abs(total - expected_contour) < 1e-10, f"Contour sum at R={R}: {total} vs {expected_contour}"
    print("[PASS] Cauchy residue theorem on Gamma_R verified to < 1e-10")

    # 6. Direct real-variable numerical evaluation of I = int_{-inf}^{inf} x^3 sin(x)/(1+x^2)^2 dx
    # Method A: Half-period alternating series S_m = 2 * int_{m*pi}^{(m+1)*pi} x^3 sin(x)/(1+x^2)^2 dx
    # with Euler transformation on the alternating tail m >= 10
    def real_integrand(x: float) -> float:
        return (x ** 3) * math.sin(x) / ((1.0 + x * x) ** 2)

    half_periods = [2.0 * simpson(real_integrand, m * math.pi, (m + 1) * math.pi, 200) for m in range(60)]
    # Sum first M terms directly, then apply repeated Euler averaging to the alternating tail
    M = 20
    direct_head = sum(half_periods[:M])
    tail = half_periods[M:]
    # Euler series acceleration for alternating series sum_{j>=0} t_j
    # Compute forward differences of (-1)^j * |t_j| via repeated midpoint averaging
    # Wait: Euler transform of sum_{j>=0} a_j (alternating): sum_{k>=0} 2^{-(k+1)} Delta^k a_0
    # where (Delta a)_j = a_j + a_{j+1} (since signs already alternate!)
    row = list(tail)
    euler_sum = 0.0
    for k in range(len(row)):
        euler_sum += row[0] / (2.0 ** (k + 1))
        row = [row[j] + row[j + 1] for j in range(len(row) - 1)]
    I_euler = direct_head + euler_sum
    exact_I = math.pi / (2.0 * math.e)
    err_euler = abs(I_euler - exact_I)
    print(f"       Direct real integral (Euler-accelerated half-periods): {I_euler:.14f}")
    print(f"       Exact closed form pi/(2e):                             {exact_I:.14f} (err={err_euler:.2e})")
    assert err_euler < 1e-11

    # Method B: Integration by parts twice -> absolutely convergent O(1/x^3) integral
    # u(x) = x^3/(1+x^2)^2
    # u'(x) = x^2*(3 - x^2)/(1+x^2)^3
    # u''(x) = (6x - 12x^3 + 2x^5) / (1+x^2)^4? Let's derive carefully:
    # u'(x) = (3x^2 - x^4)/(1+x^2)^3
    # u''(x) = [(6x - 4x^3)(1+x^2) - (3x^2 - x^4)*6x] / (1+x^2)^4
    #        = [6x + 6x^3 - 4x^3 - 4x^5 - 18x^3 + 6x^5] / (1+x^2)^4
    #        = [6x - 16x^3 + 2x^5] / (1+x^2)^4
    # Check: int_0^inf u(x) sin(x) dx = int_0^inf u'(x) cos(x) dx = -int_0^inf u''(x) sin(x) dx
    def u_pp(x: float) -> float:
        return (6.0 * x - 16.0 * (x ** 3) + 2.0 * (x ** 5)) / ((1.0 + x * x) ** 4)

    # Verify u''(x) numerically via finite difference of u(x)
    def u_fn(x: float) -> float:
        return (x ** 3) / ((1.0 + x * x) ** 2)

    h_fd = 1e-4
    for xtest in [0.5, 1.5, 3.0]:
        fd = (u_fn(xtest + h_fd) - 2.0 * u_fn(xtest) + u_fn(xtest - h_fd)) / (h_fd * h_fd)
        assert abs(fd - u_pp(xtest)) < 1e-6

    # Integrate -2 * int_0^{300} u''(x) sin(x) dx (tail bound: 2 * int_{300}^inf 2/x^3 dx = 2/300^2 ~ 2.2e-5;
    # better: use T = 5000 with 200000 subintervals? Even simpler: T = 1000*pi gives tiny boundary)
    # Integrating by parts once more or integrating to T=200*pi with Simpson:
    # On [0, 100*pi], u''(x) ~ 2/x^3, remaining oscillating tail is ~ 2 * u''(T) ~ 4/(100*pi)^3 ~ 1.3e-7!
    T = 100.0 * math.pi
    I_ibp = -2.0 * simpson(lambda x: u_pp(x) * math.sin(x), 0.0, T, 20000)
    err_ibp = abs(I_ibp - exact_I)
    print(f"       Direct real integral (twice IBP on [0, 100*pi]):       {I_ibp:.14f} (err={err_ibp:.2e})")
    assert err_ibp < 1e-6
    print("[PASS] Both independent real-variable evaluations agree with pi/(2e)")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
