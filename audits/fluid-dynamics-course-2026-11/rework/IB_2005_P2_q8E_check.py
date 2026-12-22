#!/usr/bin/env python3
"""
Independent stdlib-only verification for IB/2005/P2/q8E (Crocco/Bernoulli relation in 2D steady Euler flow).
Checks via numerical finite differences on 5 exact steady 2D inviscid incompressible flows (including conservative body force):
  1. Solid-body rotation (uniform vorticity)
  2. Unidirectional shear flow u = (U(y), 0, 0)
  3. Axisymmetric vortex psi = -0.5*ln(1 + r^2)
  4. Cellular Taylor-Green Euler flow psi = A sin(kx) sin(ly)
  5. Nonlinear Stuart vortex psi = ln(cosh y + alpha cos x) (nonlinear omega(psi) = -(1-alpha^2)e^{-2psi})

For each flow, verifies:
  - Velocity matches streamfunction u = (dpsi/dy, -dpsi/dx)
  - Incompressibility div(u) = 0
  - Vorticity omega = dv/dx - du/dy = -laplacian(psi)
  - Vector identity (u.grad)u = grad(0.5|u|^2) - u x omega
  - Steady Euler equation (u.grad)u = -grad(p)/rho - grad(chi)
  - Crocco form u x omega = grad(H) with H = p/rho + 0.5|u|^2 + chi
  - Constancy along streamlines: u . grad(H) = 0 and u . grad(psi) = 0
  - 2D evaluation: u x omega = -omega * grad(psi)
  - Relation: dH/dpsi + omega = 0
"""

import math


def grad_2d(f, x, y, h=1e-6):
    dfdx = (f(x + h, y) - f(x - h, y)) / (2 * h)
    dfdy = (f(x, y + h) - f(x, y - h)) / (2 * h)
    return dfdx, dfdy


def check_flow(name, psi_fn, u_exact, H_of_psi, dH_dpsi_fn, chi_fn, rho, points):
    h1 = 1e-6
    h2 = 1e-4

    def p_fn(x, y):
        u, v = u_exact(x, y)
        H = H_of_psi(psi_fn(x, y))
        return rho * (H - 0.5 * (u * u + v * v) - chi_fn(x, y))

    def H_xy(x, y):
        u, v = u_exact(x, y)
        return p_fn(x, y) / rho + 0.5 * (u * u + v * v) + chi_fn(x, y)

    for (x, y) in points:
        u, v = u_exact(x, y)
        psix, psiy = grad_2d(psi_fn, x, y, h1)
        vel_scale = max(math.hypot(u, v), 1.0)

        # 0. Streamfunction convention u = dpsi/dy, v = -dpsi/dx
        assert abs(u - psiy) < 1e-8 * vel_scale, f"{name}: u != dpsi/dy"
        assert abs(v + psix) < 1e-8 * vel_scale, f"{name}: v != -dpsi/dx"

        # Velocity derivatives via central finite differences
        du_dx = (u_exact(x + h1, y)[0] - u_exact(x - h1, y)[0]) / (2 * h1)
        du_dy = (u_exact(x, y + h1)[0] - u_exact(x, y - h1)[0]) / (2 * h1)
        dv_dx = (u_exact(x + h1, y)[1] - u_exact(x - h1, y)[1]) / (2 * h1)
        dv_dy = (u_exact(x, y + h1)[1] - u_exact(x, y - h1)[1]) / (2 * h1)

        # 1. Incompressibility
        div_u = du_dx + dv_dy
        assert abs(div_u) < 1e-9 * vel_scale, f"{name}: div u = {div_u}"

        # 2. Vorticity omega = dv/dx - du/dy and check omega = -laplacian(psi)
        omega = dv_dx - du_dy
        lap_psi = (
            (psi_fn(x + h2, y) - 2 * psi_fn(x, y) + psi_fn(x - h2, y))
            + (psi_fn(x, y + h2) - 2 * psi_fn(x, y) + psi_fn(x, y - h2))
        ) / (h2 * h2)
        assert abs(omega + lap_psi) < 1e-6 * max(abs(omega), 1.0), (
            f"{name}: omega ({omega}) != -lap(psi) ({-lap_psi})"
        )

        # 3. Vector identity: (u.grad)u = grad(0.5|u|^2) - u x omega
        adv_x = u * du_dx + v * du_dy
        adv_y = u * dv_dx + v * dv_dy

        ke = lambda xx, yy: 0.5 * (u_exact(xx, yy)[0] ** 2 + u_exact(xx, yy)[1] ** 2)
        gke_x, gke_y = grad_2d(ke, x, y, h1)

        # u x omega = (u, v, 0) x (0, 0, omega) = (v*omega, -u*omega, 0)
        uxw_x = v * omega
        uxw_y = -u * omega

        scale = max(math.hypot(adv_x, adv_y), math.hypot(uxw_x, uxw_y), 1.0)
        assert abs(adv_x - (gke_x - uxw_x)) < 1e-8 * scale, f"{name}: vector identity x failed"
        assert abs(adv_y - (gke_y - uxw_y)) < 1e-8 * scale, f"{name}: vector identity y failed"

        # 4. Steady Euler equation: (u.grad)u = -(1/rho) grad(p) - grad(chi)
        gp_x, gp_y = grad_2d(p_fn, x, y, h1)
        gchi_x, gchi_y = grad_2d(chi_fn, x, y, h1)
        assert abs(adv_x + gp_x / rho + gchi_x) < 1e-8 * scale, f"{name}: Euler x failed"
        assert abs(adv_y + gp_y / rho + gchi_y) < 1e-8 * scale, f"{name}: Euler y failed"

        # 5. Crocco form: u x omega = grad(H)
        gH_x, gH_y = grad_2d(H_xy, x, y, h1)
        assert abs(uxw_x - gH_x) < 1e-8 * scale, f"{name}: u x omega != grad(H) (x)"
        assert abs(uxw_y - gH_y) < 1e-8 * scale, f"{name}: u x omega != grad(H) (y)"

        # 6. Constancy along streamlines: u . grad(H) = 0 and u . grad(psi) = 0
        assert abs(u * gH_x + v * gH_y) < 1e-8 * scale * vel_scale, f"{name}: u.grad(H) != 0"
        assert abs(u * psix + v * psiy) < 1e-8 * vel_scale * vel_scale, f"{name}: u.grad(psi) != 0"

        # 7. 2D evaluation: u x omega = -omega * grad(psi)
        assert abs(uxw_x - (-omega * psix)) < 1e-8 * scale
        assert abs(uxw_y - (-omega * psiy)) < 1e-8 * scale

        # 8. Main deduction: dH/dpsi + omega = 0
        dH_dpsi = dH_dpsi_fn(psi_fn(x, y))
        assert abs(dH_dpsi + omega) < 1e-8 * max(abs(omega), 1.0), (
            f"{name}: dH/dpsi + omega = {dH_dpsi + omega}"
        )


def test_all_flows():
    rho = 1000.0
    g = 9.81
    chi = lambda x, y: g * y  # conservative body force (gravity in -y direction)
    pts = [(0.3, 0.7), (-0.8, 0.4), (1.1, -0.6), (-0.5, -0.9)]

    # 1. Solid-body rotation: psi = -0.5*Omega*(x^2+y^2), u = (-Omega*y, Omega*x)
    Omega = 1.7
    check_flow(
        "Solid-body rotation",
        psi_fn=lambda x, y: -0.5 * Omega * (x * x + y * y),
        u_exact=lambda x, y: (-Omega * y, Omega * x),
        H_of_psi=lambda psi: 10.0 - 2.0 * Omega * psi,
        dH_dpsi_fn=lambda psi: -2.0 * Omega,
        chi_fn=chi,
        rho=rho,
        points=pts,
    )

    # 2. Unidirectional exponential shear flow: psi = exp(y), u = (exp(y), 0)
    check_flow(
        "Exponential shear flow",
        psi_fn=lambda x, y: math.exp(y),
        u_exact=lambda x, y: (math.exp(y), 0.0),
        H_of_psi=lambda psi: 5.0 + 0.5 * psi * psi,
        dH_dpsi_fn=lambda psi: psi,
        chi_fn=chi,
        rho=rho,
        points=pts,
    )

    # 3. Axisymmetric vortex: psi = -0.5*ln(1+r^2), u = (-y/(1+r^2), x/(1+r^2))
    check_flow(
        "Axisymmetric vortex",
        psi_fn=lambda x, y: -0.5 * math.log(1.0 + x * x + y * y),
        u_exact=lambda x, y: (-y / (1.0 + x * x + y * y), x / (1.0 + x * x + y * y)),
        H_of_psi=lambda psi: 7.0 - 0.5 * math.exp(4.0 * psi),
        dH_dpsi_fn=lambda psi: -2.0 * math.exp(4.0 * psi),
        chi_fn=chi,
        rho=rho,
        points=pts,
    )

    # 4. Cellular Taylor-Green Euler flow: psi = A*sin(k*x)*sin(l*y)
    A, k, ell = 1.3, 1.4, 0.9
    lam = k * k + ell * ell
    check_flow(
        "Taylor-Green cellular flow",
        psi_fn=lambda x, y: A * math.sin(k * x) * math.sin(ell * y),
        u_exact=lambda x, y: (
            A * ell * math.sin(k * x) * math.cos(ell * y),
            -A * k * math.cos(k * x) * math.sin(ell * y),
        ),
        H_of_psi=lambda psi: 12.0 - 0.5 * lam * psi * psi,
        dH_dpsi_fn=lambda psi: -lam * psi,
        chi_fn=chi,
        rho=rho,
        points=pts,
    )

    # 5. Nonlinear Stuart vortex: psi = ln(cosh(y) + alpha*cos(x)), |alpha| < 1
    alpha = 0.45
    c = 1.0 - alpha * alpha
    check_flow(
        "Nonlinear Stuart vortex",
        psi_fn=lambda x, y: math.log(math.cosh(y) + alpha * math.cos(x)),
        u_exact=lambda x, y: (
            math.sinh(y) / (math.cosh(y) + alpha * math.cos(x)),
            alpha * math.sin(x) / (math.cosh(y) + alpha * math.cos(x)),
        ),
        H_of_psi=lambda psi: 3.0 - 0.5 * c * math.exp(-2.0 * psi),
        dH_dpsi_fn=lambda psi: c * math.exp(-2.0 * psi),
        chi_fn=chi,
        rho=rho,
        points=pts,
    )


if __name__ == "__main__":
    test_all_flows()
    print("ALL CHECKS PASSED for IB/2005/P2/q8E (5 exact steady 2D Euler flows verified).")
