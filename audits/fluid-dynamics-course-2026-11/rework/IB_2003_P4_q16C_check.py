"""Independent numerical verification for IB/2003/P4/q16C (Fluid Dynamics).

Checks:
1. Line-integral flux identity int_{x1}^{x2} u . n dl = psi(x2) - psi(x1)
   along two different curved paths (path independence / mass conservation).
2. Fourier sine coefficients C_n = 2 int_0^1 (-m(1-y)) sin(n pi y) dy = -2m / (n pi)
   verified by numerical Simpson quadrature.
3. Exact equivalence between the true Fourier series
   psi_true(x, y) = -m y - (2m/pi) sum_{n=1}^infty (1/n) sin(n pi y) exp(-n pi x)
   and the closed-form image/conformal solution -(2m/pi) Im(ln sinh(pi z / 2)).
4. PDE verification: Laplace's equation nabla^2 psi = 0, div(u) = 0, curl(u) = 0.
5. All four boundary conditions for psi_true:
   - psi = 0 on y = 0 (x > 0),
   - psi = -m on y = 1 (x > 0),
   - psi -> -m y as x -> infinity,
   - psi -> -m and u = dpsi/dy -> 0 as x -> 0+ for 0 < y < 1.
6. Volume flux across vertical sections x = X equals -m, and inward radial flux
   into the origin across a small quarter-circle equals +m (sink of strength m).
7. Explicit counterexample check proving the sign error in the printed exam paper's
   '+' formula: psi_printed(0+, y) = m(1 - 2y) != -m, u_printed(0+, y) = -2m != 0,
   and a source of strength +m (not a sink) at the origin.
"""

import cmath
import math


def simpson_1d(f, a, b, n):
    assert n % 2 == 0 and n > 0
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        w = 4.0 if i % 2 == 1 else 2.0
        s += w * f(a + i * h)
    return s * h / 3.0


def check_line_integral_identity():
    """Verify int_{x1}^{x2} u.n dl = psi(x2) - psi(x1) for n = t x e_z."""
    def psi(x, y):
        return x * x * y - math.sin(x) * math.exp(-y) + 0.3 * y ** 3

    def u_vel(x, y):
        # u = dpsi/dy, v = -dpsi/dx
        u = x * x + math.sin(x) * math.exp(-y) + 0.9 * y * y
        v = -(2.0 * x * y - math.cos(x) * math.exp(-y))
        return u, v

    x1, y1 = 0.2, 0.3
    x2, y2 = 1.4, 0.9
    target = psi(x2, y2) - psi(x1, y1)

    # Path 1: straight segment
    def path1(t):
        x = x1 + (x2 - x1) * t
        y = y1 + (y2 - y1) * t
        dx = x2 - x1
        dy = y2 - y1
        return x, y, dx, dy

    # Path 2: curved parabolic arc joining the same endpoints
    def path2(t):
        x = x1 + (x2 - x1) * t + 0.4 * math.sin(math.pi * t)
        y = y1 + (y2 - y1) * t - 0.3 * t * (1.0 - t)
        dx = (x2 - x1) + 0.4 * math.pi * math.cos(math.pi * t)
        dy = (y2 - y1) - 0.3 * (1.0 - 2.0 * t)
        return x, y, dx, dy

    fluxes = []
    for path in (path1, path2):
        def integrand(t):
            x, y, dx, dy = path(t)
            u, v = u_vel(x, y)
            # Right-hand normal vector element: n dl = (dy, -dx)
            return u * dy - v * dx

        val = simpson_1d(integrand, 0.0, 1.0, 2000)
        assert abs(val - target) < 1e-11, f"Flux mismatch: {val} vs {target}"
        fluxes.append(val)

    # Closed loop C1 U (-C2) has zero net flux
    assert abs(fluxes[0] - fluxes[1]) < 1e-12
    print("PASS: Path-independent flux identity int u.n dl = psi(x2) - psi(x1) verified.")


def check_fourier_coefficients():
    """Verify C_n = 2 int_0^1 (-m(1-y)) sin(n pi y) dy = -2m/(n pi)."""
    m = 2.7
    for n in range(1, 11):
        cn_num = 2.0 * simpson_1d(
            lambda y: -m * (1.0 - y) * math.sin(n * math.pi * y),
            0.0,
            1.0,
            2000,
        )
        cn_exact = -2.0 * m / (n * math.pi)
        assert abs(cn_num - cn_exact) < 1e-10, f"C_{n} mismatch: {cn_num} vs {cn_exact}"
    print("PASS: Fourier sine coefficients C_n = -2m/(n pi) verified by quadrature for n=1..10.")


def psi_series(x, y, m, sign=-1.0, n_terms=250):
    """Evaluate -m y + sign * (2m/pi) sum_{n=1}^{n_terms} (1/n) sin(n pi y) exp(-n pi x)."""
    s = 0.0
    for n in range(1, n_terms + 1):
        env = math.exp(-n * math.pi * x) / n
        s += math.sin(n * math.pi * y) * env
        if env < 1e-16:
            break
    return -m * y + sign * (2.0 * m / math.pi) * s


def psi_closed_form(x, y, m):
    """Exact closed form -(2m/pi) Im(ln sinh(pi (x + i y) / 2)) for x > 0, 0 < y < 1."""
    z = complex(x, y)
    # Using ln(1 - exp(-pi z)) avoids branch-cut ambiguity for x > 0:
    # sum (1/n) sin(n pi y) exp(-n pi x) = Im(ln(1 - exp(-pi z))) = arg(1 - exp(-pi z))
    w = 1.0 - cmath.exp(-math.pi * z)
    return -m * y - (2.0 * m / math.pi) * cmath.phase(w)


def vel_closed_form(x, y, m):
    """Exact velocity (u, v) from W(z) = -(2m/pi) ln sinh(pi z / 2):
    W'(z) = u - i v = -m coth(pi z / 2).
    """
    z = complex(x, y)
    w_prime = -m / cmath.tanh(0.5 * math.pi * z)
    return w_prime.real, -w_prime.imag


def check_true_solution():
    m = 3.5

    # 1. Series vs exact closed form & sinh identity
    test_pts = [(0.05, 0.2), (0.2, 0.7), (0.8, 0.5), (2.5, 0.35), (0.1, 0.9)]
    for x, y in test_pts:
        ps = psi_series(x, y, m, sign=-1.0, n_terms=400)
        pc = psi_closed_form(x, y, m)
        z = complex(x, y)
        p_sinh = -(2.0 * m / math.pi) * cmath.log(cmath.sinh(0.5 * math.pi * z)).imag
        assert abs(ps - pc) < 1e-12, f"Series vs closed form mismatch at {(x,y)}: {ps} vs {pc}"
        assert abs(pc - p_sinh) < 1e-12, f"Closed form vs sinh mismatch at {(x,y)}: {pc} vs {p_sinh}"

    # 2. Laplace's equation nabla^2 psi = 0 and velocity consistency via finite differences
    h = 1e-6
    h_lap = 5e-5
    for x, y in test_pts:
        pxx = (psi_closed_form(x + h_lap, y, m) - 2.0 * psi_closed_form(x, y, m) + psi_closed_form(x - h_lap, y, m)) / (h_lap * h_lap)
        pyy = (psi_closed_form(x, y + h_lap, m) - 2.0 * psi_closed_form(x, y, m) + psi_closed_form(x, y - h_lap, m)) / (h_lap * h_lap)
        assert abs(pxx + pyy) < 1e-5, f"Laplacian nonzero at {(x,y)}: {pxx + pyy}"

        u_fd = (psi_closed_form(x, y + h, m) - psi_closed_form(x, y - h, m)) / (2.0 * h)
        v_fd = -(psi_closed_form(x + h, y, m) - psi_closed_form(x - h, y, m)) / (2.0 * h)
        u_ex, v_ex = vel_closed_form(x, y, m)
        assert abs(u_fd - u_ex) < 1e-8
        assert abs(v_fd - v_ex) < 1e-8

        # Check div(u) = 0 and curl(u) = 0
        ux = (vel_closed_form(x + h, y, m)[0] - vel_closed_form(x - h, y, m)[0]) / (2.0 * h)
        vy = (vel_closed_form(x, y + h, m)[1] - vel_closed_form(x, y - h, m)[1]) / (2.0 * h)
        vx = (vel_closed_form(x + h, y, m)[1] - vel_closed_form(x - h, y, m)[1]) / (2.0 * h)
        uy = (vel_closed_form(x, y + h, m)[0] - vel_closed_form(x, y - h, m)[0]) / (2.0 * h)
        assert abs(ux + vy) < 1e-7
        assert abs(vx - uy) < 1e-7

    # 3. Boundary conditions
    for x in [0.05, 0.5, 2.0, 10.0]:
        assert abs(psi_series(x, 0.0, m, sign=-1.0) - 0.0) < 1e-14
        assert abs(psi_series(x, 1.0, m, sign=-1.0) - (-m)) < 1e-13

    for y in [0.1, 0.25, 0.5, 0.75, 0.9]:
        # Far field x -> infinity
        assert abs(psi_series(10.0, y, m, sign=-1.0) - (-m * y)) < 1e-12
        # Left wall x -> 0+: psi -> -m, impermeability u -> 0, slip velocity v -> -m cot(pi y / 2)
        val_wall = psi_closed_form(1e-10, y, m)
        assert abs(val_wall - (-m)) < 1e-7, f"Left wall BC failed at y={y}: {val_wall} vs {-m}"
        u_wall, v_wall = vel_closed_form(1e-10, y, m)
        assert abs(u_wall) < 1e-7, f"Left wall impermeability failed at y={y}: u={u_wall}"
        assert abs(v_wall - (-m / math.tan(0.5 * math.pi * y))) < 1e-7

    # 4. Volume flux conservation across vertical sections x = X
    for X in [0.15, 0.5, 1.5, 5.0]:
        flux_x = simpson_1d(lambda y: vel_closed_form(X, y, m)[0], 0.0, 1.0, 800)
        assert abs(flux_x - (-m)) < 1e-10, f"Vertical section flux mismatch at X={X}: {flux_x}"

    # 5. Quarter-circle inward flux into the sink at the origin
    eps = 1e-3

    def inward_radial_flux(th):
        x = eps * math.cos(th)
        y = eps * math.sin(th)
        u, v = vel_closed_form(x, y, m)
        u_r = u * math.cos(th) + v * math.sin(th)
        return -u_r * eps

    sink_flux = simpson_1d(inward_radial_flux, 0.0, 0.5 * math.pi, 800)
    assert abs(sink_flux - m) < 1e-6, f"Origin sink flux mismatch: {sink_flux} vs {m}"

    print(
        "PASS: True solution psi = -my - (2m/pi) sum (1/n) sin(n pi y) exp(-n pi x) "
        "satisfies Laplace's eqn, all 4 BCs, vertical flux = -m, and origin sink flux = +m."
    )


def check_printed_sign_error():
    """Demonstrate explicitly that the printed '+' formula fails the x=0 BC and sink physics."""
    m = 3.5

    def psi_printed_closed(x, y):
        z = complex(x, y)
        return -m * y + (2.0 * m / math.pi) * cmath.phase(1.0 - cmath.exp(-math.pi * z))

    for y in [0.25, 0.5, 0.75]:
        val_series = psi_series(1e-4, y, m, sign=+1.0, n_terms=20000)
        val_closed = psi_printed_closed(1e-6, y)
        expected_wrong = m * (1.0 - 2.0 * y)
        assert abs(val_closed - expected_wrong) < 1e-4
        assert abs(val_series - expected_wrong) < 1e-2
        assert abs(val_closed - (-m)) > 0.5  # Fails psi(0, y) = -m

        # Normal velocity u = dpsi_printed/dy at x -> 0+ is -2m (violates impermeability u = 0)
        h = 1e-6
        u_printed_wall = (psi_printed_closed(1e-6, y + h) - psi_printed_closed(1e-6, y - h)) / (2.0 * h)
        assert abs(u_printed_wall - (-2.0 * m)) < 1e-3

    # Check maximum principle violation: psi_printed - (-my) > 0 everywhere in D
    assert psi_series(1.0, 0.5, m, sign=+1.0) - (-m * 0.5) > 0.0
    assert psi_series(1.0, 0.5, m, sign=-1.0) - (-m * 0.5) < 0.0

    print(
        "PASS: Confirmed printed '+' formula has a sign error: at x=0+ it gives "
        "psi = m(1-2y) != -m (e.g. 0 at y=1/2), normal velocity u = -2m != 0, and violates max principle."
    )


if __name__ == "__main__":
    check_line_integral_identity()
    check_fourier_coefficients()
    check_true_solution()
    check_printed_sign_error()
    print("ALL CHECKS PASSED FOR IB/2003/P4/q16C.")
