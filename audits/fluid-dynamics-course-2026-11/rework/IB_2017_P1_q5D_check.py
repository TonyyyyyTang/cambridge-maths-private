"""Independent numerical verification for IB/2017/P1/q5D (Fluid Dynamics).

Checks:
1. Flow (i) u = (2xy, x^2 + y^2):
   - Divergence div(u) = 4y (not incompressible).
   - Vorticity omega_z = dv/dx - du/dy = 0 (irrotational).
   - Velocity potential phi_1(x, y) = x^2 y + y^3/3 satisfies grad(phi_1) = u.
   - Streamline invariant (x^2 - y^2)/x verified via RK4 integration.
2. Flow (ii) u = (-2y, -2x):
   - Divergence div(u) = 0 (incompressible).
   - Vorticity omega_z = 0 (irrotational).
   - Velocity potential phi_2(x, y) = -2xy satisfies grad(phi_2) = u.
   - Stream function psi_2(x, y) = x^2 - y^2 satisfies (dpsi/dy, -dpsi/dx) = u.
   - Complex potential w(z) = i z^2 satisfies w(z) = phi_2 + i psi_2 and w'(z) = u - i v.
   - Orthogonality grad(phi_2) . grad(psi_2) = 0.
   - RK4 streamline integration in all 4 hyperbolic sectors and along the separatrix rays y = +/- x,
     confirming conservation of psi_2 and exact flow directions.
"""

import math


def fd_partial_x(f, x, y, h=1e-5):
    return (f(x + h, y) - f(x - h, y)) / (2.0 * h)


def fd_partial_y(f, x, y, h=1e-5):
    return (f(x, y + h) - f(x, y - h)) / (2.0 * h)


def rk4_step(vel, x, y, dt):
    u1, v1 = vel(x, y)
    u2, v2 = vel(x + 0.5 * dt * u1, y + 0.5 * dt * v1)
    u3, v3 = vel(x + 0.5 * dt * u2, y + 0.5 * dt * v2)
    u4, v4 = vel(x + dt * u3, y + dt * v3)
    return (
        x + (dt / 6.0) * (u1 + 2.0 * u2 + 2.0 * u3 + u4),
        y + (dt / 6.0) * (v1 + 2.0 * v2 + 2.0 * v3 + v4),
    )


def check_flow_i():
    def u1(x, y):
        return 2.0 * x * y

    def v1(x, y):
        return x * x + y * y

    def phi1(x, y):
        return x * x * y + (y ** 3) / 3.0

    test_pts = [(1.2, -0.7), (-2.3, 1.5), (0.4, 3.1), (-1.1, -2.2), (2.5, 0.0)]
    for x, y in test_pts:
        div_u = fd_partial_x(u1, x, y) + fd_partial_y(v1, x, y)
        omega_z = fd_partial_x(v1, x, y) - fd_partial_y(u1, x, y)
        assert abs(div_u - 4.0 * y) < 1e-8, f"Flow (i) div mismatch at {(x,y)}: {div_u}"
        assert abs(omega_z) < 1e-8, f"Flow (i) curl nonzero at {(x,y)}: {omega_z}"

        dphidx = fd_partial_x(phi1, x, y)
        dphidy = fd_partial_y(phi1, x, y)
        assert abs(dphidx - u1(x, y)) < 1e-8
        assert abs(dphidy - v1(x, y)) < 1e-8

    # Confirm non-zero divergence away from y = 0
    assert abs(fd_partial_x(u1, 1.0, 1.0) + fd_partial_y(v1, 1.0, 1.0) - 4.0) < 1e-8

    # Verify streamline invariant (x^2 - y^2)/x via RK4
    x, y = 1.5, -0.8
    inv0 = (x * x - y * y) / x
    for _ in range(200):
        x, y = rk4_step(lambda a, b: (u1(a, b), v1(a, b)), x, y, 0.002)
    inv1 = (x * x - y * y) / x
    assert abs(inv1 - inv0) < 1e-9, f"Flow (i) invariant drifted: {inv0} -> {inv1}"
    print("PASS: Flow (i) not incompressible (div=4y), irrotational (omega_z=0), phi=x^2 y + y^3/3.")


def check_flow_ii():
    def u2(x, y):
        return -2.0 * y

    def v2(x, y):
        return -2.0 * x

    def phi2(x, y):
        return -2.0 * x * y

    def psi2(x, y):
        return x * x - y * y

    test_pts = [(1.2, -0.7), (-2.3, 1.5), (0.4, 3.1), (-1.1, -2.2), (0.0, 0.0)]
    for x, y in test_pts:
        div_u = fd_partial_x(u2, x, y) + fd_partial_y(v2, x, y)
        omega_z = fd_partial_x(v2, x, y) - fd_partial_y(u2, x, y)
        assert abs(div_u) < 1e-9, f"Flow (ii) div nonzero at {(x,y)}: {div_u}"
        assert abs(omega_z) < 1e-9, f"Flow (ii) curl nonzero at {(x,y)}: {omega_z}"

        dphidx = fd_partial_x(phi2, x, y)
        dphidy = fd_partial_y(phi2, x, y)
        assert abs(dphidx - u2(x, y)) < 1e-9
        assert abs(dphidy - v2(x, y)) < 1e-9

        dpsidy = fd_partial_y(psi2, x, y)
        minus_dpsidx = -fd_partial_x(psi2, x, y)
        assert abs(dpsidy - u2(x, y)) < 1e-9
        assert abs(minus_dpsidx - v2(x, y)) < 1e-9

        # Orthogonality of equipotentials and streamlines
        dot = dphidx * (-minus_dpsidx) + dphidy * dpsidy
        assert abs(dot) < 1e-9

        # Complex potential check: w(z) = i z^2
        z = complex(x, y)
        w = 1j * (z ** 2)
        assert abs(w.real - phi2(x, y)) < 1e-12
        assert abs(w.imag - psi2(x, y)) < 1e-12
        dw_dz = 2j * z
        assert abs(dw_dz - complex(u2(x, y), -v2(x, y))) < 1e-12

    # Check stagnation point only at origin
    assert u2(0.0, 0.0) == 0.0 and v2(0.0, 0.0) == 0.0

    # Check separatrix rays:
    # y = x (x > 0): inward (u < 0, v < 0); y = x (x < 0): inward (u > 0, v > 0)
    assert u2(1.0, 1.0) < 0 and v2(1.0, 1.0) < 0
    assert u2(-1.0, -1.0) > 0 and v2(-1.0, -1.0) > 0
    # y = -x (x > 0): outward (u > 0, v < 0); y = -x (x < 0): outward (u < 0, v > 0)
    assert u2(1.0, -1.0) > 0 and v2(1.0, -1.0) < 0
    assert u2(-1.0, 1.0) < 0 and v2(-1.0, 1.0) > 0

    # Check exact analytical solution of particle trajectories along y = +/- x:
    # For x0 = y0, x(t) = y(t) = x0 exp(-2t) (inflow); for x0 = -y0, x(t) = -y(t) = x0 exp(+2t) (outflow)
    x, y = 2.0, 2.0
    t_total = 0.5
    steps = 500
    dt = t_total / steps
    for _ in range(steps):
        x, y = rk4_step(lambda a, b: (u2(a, b), v2(a, b)), x, y, dt)
    assert abs(x - 2.0 * math.exp(-2.0 * t_total)) < 1e-11
    assert abs(y - 2.0 * math.exp(-2.0 * t_total)) < 1e-11

    x, y = 1.0, -1.0
    for _ in range(steps):
        x, y = rk4_step(lambda a, b: (u2(a, b), v2(a, b)), x, y, dt)
    assert abs(x - 1.0 * math.exp(2.0 * t_total)) < 1e-11
    assert abs(y - (-1.0 * math.exp(2.0 * t_total))) < 1e-11

    # Check conservation of psi_2 = x^2 - y^2 and direction of traversal in all 4 sectors
    sector_starts = [
        ("right (k>0, x>0)", 2.0, 1.0, lambda u, v: v < 0),
        ("left (k>0, x<0)", -2.0, -1.0, lambda u, v: v > 0),
        ("top (k<0, y>0)", 1.0, 2.0, lambda u, v: u < 0),
        ("bottom (k<0, y<0)", -1.0, -2.0, lambda u, v: u > 0),
    ]
    for name, x0, y0, dir_check in sector_starts:
        x, y = x0, y0
        k0 = psi2(x, y)
        for _ in range(400):
            u, v = u2(x, y), v2(x, y)
            assert dir_check(u, v), f"Direction failed in {name} at {(x,y)}: {(u,v)}"
            x, y = rk4_step(lambda a, b: (u2(a, b), v2(a, b)), x, y, 0.002)
            assert abs(psi2(x, y) - k0) < 1e-10, f"psi drifted in {name}: {k0} -> {psi2(x,y)}"

    print(
        "PASS: Flow (ii) incompressible & irrotational, phi=-2xy, psi=x^2-y^2, "
        "w(z)=iz^2, and all 4 hyperbolic sectors + separatrices verified."
    )


if __name__ == "__main__":
    check_flow_i()
    check_flow_ii()
    print("ALL CHECKS PASSED FOR IB/2017/P1/q5D.")
