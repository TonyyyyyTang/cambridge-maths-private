"""Independent verification for IB/2016/P2/q7C (Couette-Poiseuille flow)."""

import math
from fractions import Fraction


def u_general(y, U, G, mu, h):
    return (U / h) * y + (G / (2.0 * mu)) * y * (h - y)


def du_dy_general(y, U, G, mu, h):
    return (U / h) + (G / (2.0 * mu)) * (h - 2.0 * y)


def simpson(f, a, b, n=1000):
    assert n % 2 == 0
    dx = (b - a) / n
    total = f(a) + f(b)
    for i in range(1, n):
        x = a + i * dx
        total += (4.0 if i % 2 == 1 else 2.0) * f(x)
    return total * dx / 3.0


def main():
    test_cases = [
        (1.5, 2.3, 0.7, 1.2),
        (-0.8, 4.1, 1.3, 0.5),
        (0.0, -3.2, 0.4, 2.0),
        (2.7, 0.0, 1.1, 0.9),
    ]

    eps1 = 1e-5
    eps2 = 1e-3

    # 1. Verify ODE, BCs, and general flow rate for arbitrary (U, G, mu, h)
    for U, G, mu, h in test_cases:
        # Boundary conditions
        assert abs(u_general(0.0, U, G, mu, h)) < 1e-14
        assert abs(u_general(h, U, G, mu, h) - U) < 1e-14

        # ODE: mu * u''(y) = -G via central finite differences at interior points
        for frac in (0.1, 0.35, 0.5, 0.72, 0.9):
            y = frac * h
            u_prime_fd = (
                u_general(y + eps1, U, G, mu, h) - u_general(y - eps1, U, G, mu, h)
            ) / (2.0 * eps1)
            u_dprime_fd = (
                u_general(y + eps2, U, G, mu, h)
                - 2.0 * u_general(y, U, G, mu, h)
                + u_general(y - eps2, U, G, mu, h)
            ) / (eps2 * eps2)

            assert abs(u_prime_fd - du_dy_general(y, U, G, mu, h)) < 1e-9
            residual = mu * u_dprime_fd + G
            assert abs(residual) < 1e-8, f"ODE residual too large: {residual}"

        # General flow rate Q = U*h/2 + G*h^3/(12*mu)
        Q_num = simpson(lambda y: u_general(y, U, G, mu, h), 0.0, h)
        Q_exact = 0.5 * U * h + G * (h ** 3) / (12.0 * mu)
        assert abs(Q_num - Q_exact) < 1e-12

        # Control-volume force balance per unit length in x:
        # pressure force G*h + top plate force (+mu*u'(h)) + bottom plate force (-mu*u'(0)) = 0
        tau_top_on_fluid = mu * du_dy_general(h, U, G, mu, h)
        tau_bot_on_fluid = -mu * du_dy_general(0.0, U, G, mu, h)
        assert abs(G * h + tau_top_on_fluid + tau_bot_on_fluid) < 1e-12

    # 2. Verify part (c): zero bottom-plate viscous shear stress
    for G, mu, h in [(2.3, 0.7, 1.2), (-4.1, 1.3, 0.5), (1.0, 0.25, 3.0)]:
        U_zero_shear = -G * (h ** 2) / (2.0 * mu)

        # Shear stress on bottom plate: tau_w = mu * u'(0) == 0
        tau_bot = mu * du_dy_general(0.0, U_zero_shear, G, mu, h)
        assert abs(tau_bot) < 1e-14

        # Check simplified velocity profile u(y) = -(G / (2*mu)) * y^2
        for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
            y = frac * h
            u_from_gen = u_general(y, U_zero_shear, G, mu, h)
            u_simplified = -(G / (2.0 * mu)) * (y ** 2)
            assert abs(u_from_gen - u_simplified) < 1e-14

        # Resulting flow rate Q = -G*h^3/(6*mu) = U_zero_shear * h / 3
        Q_num = simpson(lambda y: u_general(y, U_zero_shear, G, mu, h), 0.0, h)
        Q_formula_G = -G * (h ** 3) / (6.0 * mu)
        Q_formula_U = U_zero_shear * h / 3.0
        assert abs(Q_num - Q_formula_G) < 1e-13
        assert abs(Q_formula_G - Q_formula_U) < 1e-14

        # Control volume balance: top plate drag fully balances pressure gradient
        tau_top_on_fluid = mu * du_dy_general(h, U_zero_shear, G, mu, h)
        assert abs(G * h + tau_top_on_fluid) < 1e-13

    # 3. Exact rational algebra check for coefficients
    # With dimensionless eta = y/h, U* = U / (G h^2 / mu) = -1/2:
    # Q* = U*/2 + 1/12 = -1/4 + 1/12 = -1/6
    U_star = Fraction(-1, 2)
    Q_star = U_star * Fraction(1, 2) + Fraction(1, 12)
    assert Q_star == Fraction(-1, 6)
    assert Q_star == U_star * Fraction(1, 3)

    print("IB/2016/P2/q7C checks passed:")
    print("  - ODE mu u''(y) = -G and BCs u(0)=0, u(h)=U verified across all test cases")
    print("  - General flux Q = Uh/2 + Gh^3/(12*mu) and control-volume force balance verified")
    print("  - Zero bottom shear stress: U = -Gh^2/(2*mu), u(y) = -(G/(2*mu)) y^2 verified")
    print("  - Resulting flow rate: Q = -Gh^3/(6*mu) = Uh/3 verified numerically & rationally")


if __name__ == "__main__":
    main()
