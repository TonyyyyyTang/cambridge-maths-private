"""Verification script for IB/2008/P1/q5B (2D stream function and streamlines)."""
import math


def u_field(x, y):
    return math.exp(y) * math.sinh(x), -math.exp(y) * math.cosh(x)


def psi(x, y):
    return math.exp(y) * math.sinh(x)


def check_divergence_and_streamfunction():
    h = 1e-6
    pts = [
        (0.0, 0.0),
        (0.7, -1.2),
        (-1.3, 0.5),
        (2.1, 1.4),
        (-0.4, -2.0),
        (3.0, -0.5),
    ]
    max_div_err = 0.0
    max_psi_err = 0.0
    for x, y in pts:
        u, v = u_field(x, y)
        # Central differences for divergence
        du_dx = (u_field(x + h, y)[0] - u_field(x - h, y)[0]) / (2 * h)
        dv_dy = (u_field(x, y + h)[1] - u_field(x, y - h)[1]) / (2 * h)
        div = du_dx + dv_dy
        max_div_err = max(max_div_err, abs(div))

        # Central differences for streamfunction u = psi_y, v = -psi_x
        dpsi_dy = (psi(x, y + h) - psi(x, y - h)) / (2 * h)
        dpsi_dx = (psi(x + h, y) - psi(x - h, y)) / (2 * h)
        max_psi_err = max(max_psi_err, abs(dpsi_dy - u), abs(-dpsi_dx - v))

    assert max_div_err < 1e-7, f"Divergence error too large: {max_div_err}"
    assert max_psi_err < 1e-7, f"Streamfunction error too large: {max_psi_err}"
    print(f"[PASS] div(u)=0 max error: {max_div_err:.3e}")
    print(f"[PASS] u=psi_y, v=-psi_x max error: {max_psi_err:.3e}")


def check_streamlines_and_asymptotics():
    # For c > 0, y(x) = ln(c) - ln(sinh(x)) on x > 0
    h = 1e-6
    for c in [0.1, 1.0, 3.5]:
        for x in [0.2, 0.8, 1.5, 4.0]:
            y = math.log(c) - math.log(math.sinh(x))
            # Check psi(x, y) == c
            assert abs(psi(x, y) - c) < 1e-12
            # Check dy/dx == v/u == -coth(x) < -1
            u, v = u_field(x, y)
            dydx_num = (
                (math.log(c) - math.log(math.sinh(x + h)))
                - (math.log(c) - math.log(math.sinh(x - h)))
            ) / (2 * h)
            coth_x = math.cosh(x) / math.sinh(x)
            assert abs(dydx_num - (v / u)) < 1e-8
            assert abs(dydx_num - (-coth_x)) < 1e-8
            assert dydx_num < -1.0
            # Check d2y/dx2 == 1/sinh^2(x) > 0 (convexity)
            y_plus = math.log(c) - math.log(math.sinh(x + h))
            y_minus = math.log(c) - math.log(math.sinh(x - h))
            d2ydx2_num = (y_plus - 2 * y + y_minus) / (h * h)
            d2ydx2_exact = 1.0 / (math.sinh(x) ** 2)
            assert abs(d2ydx2_num - d2ydx2_exact) < 1e-3 * max(1.0, d2ydx2_exact)
            assert d2ydx2_exact > 0.0
            # Check speed along streamline: |u| = c * sqrt(2 + csch^2(x))
            speed = math.hypot(u, v)
            speed_exact = c * math.sqrt(2.0 + 1.0 / (math.sinh(x) ** 2))
            assert abs(speed - speed_exact) < 1e-12

        # Check oblique asymptote y(x) -> -x + ln(2c) from above as x -> +inf
        x_large = 10.0
        y_large = math.log(c) - math.log(math.sinh(x_large))
        asymp = -x_large + math.log(2.0 * c)
        diff = y_large - asymp
        # Exact diff = -ln(1 - e^{-2x}) ~ e^{-2x} > 0
        expected_diff = -math.log(1.0 - math.exp(-2.0 * x_large))
        assert diff > 0.0
        assert abs(diff - expected_diff) < 1e-12

        # Check vertical asymptote as x -> 0+: y(x) - (ln(c) - ln(x)) = -ln(sinh(x)/x) ~ -x^2/6
        x_small = 1e-3
        y_small = math.log(c) - math.log(math.sinh(x_small))
        vert_approx = math.log(c) - math.log(x_small)
        assert abs((y_small - vert_approx) - (-(x_small ** 2) / 6.0)) < 1e-10

    # Check reflection symmetry for c < 0
    for c in [-0.5, -2.0]:
        for x in [-0.3, -1.2, -3.0]:
            y = math.log(abs(c)) - math.log(math.sinh(abs(x)))
            assert abs(psi(x, y) - c) < 1e-12
            u, v = u_field(x, y)
            assert u < 0.0 and v < 0.0
            assert v / u > 1.0  # dy/dx = -coth(x) = coth(|x|) > 1

    # Check x = 0 streamline (c = 0)
    for y in [-3.0, 0.0, 2.5]:
        assert psi(0.0, y) == 0.0
        u, v = u_field(0.0, y)
        assert u == 0.0 and v < 0.0

    # Check vorticity omega_z = v_x - u_y = -2 e^y sinh(x)
    x0, y0 = 1.1, -0.4
    dv_dx = (u_field(x0 + h, y0)[1] - u_field(x0 - h, y0)[1]) / (2 * h)
    du_dy = (u_field(x0, y0 + h)[0] - u_field(x0, y0 - h)[0]) / (2 * h)
    omega = dv_dx - du_dy
    omega_exact = -2.0 * math.exp(y0) * math.sinh(x0)
    assert abs(omega - omega_exact) < 1e-7

    print("[PASS] Streamlines y = ln|c| - ln(sinh|x|), slopes, convexity, asymptotes, and symmetry verified.")


if __name__ == "__main__":
    check_divergence_and_streamfunction()
    check_streamlines_and_asymptotics()
    print("ALL CHECKS PASSED FOR IB/2008/P1/q5B")
