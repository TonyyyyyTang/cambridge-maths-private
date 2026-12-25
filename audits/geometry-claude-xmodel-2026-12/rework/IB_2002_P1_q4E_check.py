#!/usr/bin/env python3
"""
Independent pure-Python verification for IB/2002/P1/q4E.
Verifies all geometric and group-theoretic steps for finite groups of
orientation-preserving isometries of both R^2 and H^2 (Poincare disc model D):
1. R^2: finite groups of rotations about arbitrary centres p; smallest enclosing
   Euclidean disc centre recovers p (and equals barycentre); uniqueness of disc
   centre witness; conjugation to SO(2) ~ S^1; minimal positive angle generates group.
2. H^2 (Poincare disc D):
   - Exact preservation of metric ds = 2|dz|/(1-|z|^2) and hyperbolic distance rho
     by phi_p(z) = (z - p)/(1 - conj(p)*z) and general Mobius maps in PSU(1,1).
   - Uniqueness of hyperbolic disc centre witness construction.
   - Concrete finite groups G = phi_p^{-1} H_n phi_p of various orders n and centres p:
     orbit E = G.x0, numerical minimization of max_{z in E} rho(q, z) uniquely
     recovers p (while Euclidean barycentre of E is NOT fixed by G!).
   - Conjugation by phi_p sends every element to z -> exp(i*theta)*z fixing 0,
     and minimal positive angle generates H ~ G (cyclic of order n).
3. Non-commuting elliptic elements with distinct centres generate an infinite group
   (demonstrating why finiteness is essential).
"""

import cmath
import math
import random


# ---------------- Euclidean helpers ----------------

def euc_dist(z1: complex, z2: complex) -> float:
    return abs(z1 - z2)


def smallest_enclosing_disc_euc(pts):
    """Exact O(n^3) smallest enclosing Euclidean disc for a finite set of points in C."""
    pts = list(pts)
    n = len(pts)
    assert n >= 1
    if n == 1:
        return pts[0], 0.0

    best_c = None
    best_r = float("inf")

    def covers(c, r):
        return all(abs(p - c) <= r + 1e-11 for p in pts)

    # All 2-point circles
    for i in range(n):
        for j in range(i + 1, n):
            c = 0.5 * (pts[i] + pts[j])
            r = 0.5 * abs(pts[i] - pts[j])
            if r < best_r and covers(c, r):
                best_c, best_r = c, r

    # All 3-point circumcircles
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                a, b, d = pts[i], pts[j], pts[k]
                # Cross product (b-a) x (d-a)
                ba = b - a
                da = d - a
                area2 = ba.real * da.imag - ba.imag * da.real
                if abs(area2) < 1e-14:
                    continue
                # Circumcentre relative to a
                ba2 = abs(ba) ** 2
                da2 = abs(da) ** 2
                ux = (ba2 * da.imag - da2 * ba.imag) / (2.0 * area2)
                uy = (da2 * ba.real - ba2 * da.real) / (2.0 * area2)
                c = a + complex(ux, uy)
                r = abs(c - a)
                if r < best_r and covers(c, r):
                    best_c, best_r = c, r

    assert best_c is not None
    return best_c, best_r


# ---------------- Hyperbolic (Poincare disc D) helpers ----------------

def hyp_dist(z: complex, w: complex) -> float:
    assert abs(z) < 1.0 and abs(w) < 1.0
    m = abs((z - w) / (1.0 - w.conjugate() * z))
    return 2.0 * math.atanh(min(m, 1.0 - 1e-15))


def mobius_apply(theta: float, a: complex, z: complex) -> complex:
    return cmath.exp(1j * theta) * (z - a) / (1.0 - a.conjugate() * z)


def phi_p(p: complex, z: complex) -> complex:
    """Orientation-preserving isometry of D sending p -> 0."""
    return (z - p) / (1.0 - p.conjugate() * z)


def phi_p_inv(p: complex, z: complex) -> complex:
    """Inverse of phi_p, sending 0 -> p."""
    return (z + p) / (1.0 + p.conjugate() * z)


def hyp_midpoint(z1: complex, z2: complex):
    """Exact hyperbolic midpoint and half-distance of z1, z2 in the Poincare disc D."""
    if abs(z1 - z2) < 1e-15:
        return z1, 0.0
    w = phi_p(z1, z2)
    r = abs(w)
    m = math.tanh(0.5 * math.atanh(r)) * (w / r)
    c = phi_p_inv(z1, m)
    return c, 0.5 * hyp_dist(z1, z2)


def hyp_circumcircle(a: complex, b: complex, d: complex):
    """
    If the Euclidean circumcircle of a, b, d lies strictly inside the open unit disc D,
    return its exact hyperbolic centre c_H and hyperbolic radius R_H; else return None.
    (A Euclidean circle |z - c_E| = r_E strictly inside D is a hyperbolic circle whose
    hyperbolic centre lies on the diameter through 0 and c_E.)
    """
    ba = b - a
    da = d - a
    area2 = ba.real * da.imag - ba.imag * da.real
    if abs(area2) < 1e-14:
        return None
    ba2 = abs(ba) ** 2
    da2 = abs(da) ** 2
    ux = (ba2 * da.imag - da2 * ba.imag) / (2.0 * area2)
    uy = (da2 * ba.real - ba2 * da.real) / (2.0 * area2)
    c_e = a + complex(ux, uy)
    r_e = abs(c_e - a)
    s = abs(c_e)
    if s + r_e >= 1.0 - 1e-12:
        # Not a compact hyperbolic circle (horocycle or hypercycle)
        return None
    if s < 1e-15:
        return 0j, 2.0 * math.atanh(r_e)
    t_near = s - r_e
    t_far = s + r_e
    a_h = math.atanh(t_near)
    b_h = math.atanh(t_far)
    t_star = math.tanh(0.5 * (a_h + b_h))
    c_h = t_star * (c_e / s)
    r_h = b_h - a_h
    return c_h, r_h


def smallest_enclosing_disc_hyp(pts, init=0j):
    """
    Exact O(n^3) smallest enclosing hyperbolic disc in D (checking all 2-point
    hyperbolic-diameter circles and all 3-point hyperbolic circumcircles), plus
    local optimality check confirming max_{z in pts} rho(q, z) strictly increases
    around the returned centre.
    """
    pts = list(pts)
    n = len(pts)
    assert n >= 1
    if n == 1:
        return pts[0], 0.0

    best_c = None
    best_r = float("inf")

    def covers(c, r):
        return all(hyp_dist(c, z) <= r + 1e-11 for z in pts)

    # All 2-point hyperbolic diameter discs
    for i in range(n):
        for j in range(i + 1, n):
            c, r = hyp_midpoint(pts[i], pts[j])
            if r < best_r and covers(c, r):
                best_c, best_r = c, r

    # All 3-point hyperbolic circumdiscs
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                res = hyp_circumcircle(pts[i], pts[j], pts[k])
                if res is None:
                    continue
                c, r = res
                if r < best_r and covers(c, r):
                    best_c, best_r = c, r

    assert best_c is not None
    # Verify strict local optimality by testing perturbations around best_c
    eps = 1e-6
    for k in range(32):
        q = best_c + eps * cmath.exp(2j * math.pi * k / 32.0)
        if abs(q) < 1.0:
            val = max(hyp_dist(q, z) for z in pts)
            assert val > best_r - 1e-12
    return best_c, best_r


def verify_cyclic_S1(elements):
    """
    Given a finite list of unit complex numbers (a subgroup K <= S^1),
    verify the minimal-positive-angle proof produces a generator of K.
    """
    n = len(elements)
    assert n >= 1
    if n == 1:
        assert abs(elements[0] - 1.0) < 1e-12
        return 1.0 + 0j, 0.0

    angles = []
    for z in elements:
        assert abs(abs(z) - 1.0) < 1e-12
        ang = math.atan2(z.imag, z.real) % (2.0 * math.pi)
        if ang > 1e-10 and (2.0 * math.pi - ang) > 1e-10:
            angles.append(ang)
    theta0 = min(angles)
    zeta = cmath.exp(1j * theta0)
    # Check theta0 = 2*pi / n and every element is a power of zeta
    assert abs(theta0 - 2.0 * math.pi / n) < 1e-10
    generated = [zeta ** k for k in range(n)]
    for z in elements:
        assert min(abs(z - g) for g in generated) < 1e-10
    return zeta, theta0


def main():
    rng = random.Random(20020104)

    print("=== 1. Euclidean Plane R^2 Verification ===")
    euc_cases = [
        (1, 2.5 - 1.3j, 4.0 + 0.5j),
        (2, -3.1 + 2.2j, 1.0 - 0.7j),
        (3, 1.7 + 4.2j, -2.0 + 1.1j),
        (5, -0.8 - 5.4j, 3.3 + 2.1j),
        (7, 6.2 - 0.9j, 0.0 + 0.0j),
        (12, -2.4 + 3.6j, 5.1 - 1.2j),
    ]
    for n, p, x0 in euc_cases:
        # Build G = rotations of order n about p
        G = [lambda z, k=k, p=p, n=n: p + cmath.exp(2j * math.pi * k / n) * (z - p) for k in range(n)]
        # Verify each element is an orientation-preserving isometry fixing p
        for g in G:
            assert abs(g(p) - p) < 1e-12
            z1, z2 = rng.uniform(-5, 5) + 1j * rng.uniform(-5, 5), rng.uniform(-5, 5) + 1j * rng.uniform(-5, 5)
            assert abs(euc_dist(g(z1), g(z2)) - euc_dist(z1, z2)) < 1e-12
            # Check determinant of linear part = +1
            e1 = g(1 + 0j) - g(0j)
            e2 = g(1j) - g(0j)
            det = e1.real * e2.imag - e1.imag * e2.real
            assert abs(det - 1.0) < 1e-12

        # Orbit E = G.x0
        E = [g(x0) for g in G]
        c_disc, r_disc = smallest_enclosing_disc_euc(E)
        bary = sum(E) / len(E)
        if n > 1:
            assert abs(c_disc - p) < 1e-11
            assert abs(bary - p) < 1e-11
        else:
            # For n=1, orbit is {x0}, smallest disc centre is x0, which is fixed by trivial group!
            assert abs(c_disc - x0) < 1e-11
            p_fix = c_disc
            p = p_fix

        # Conjugate by T_p^{-1}: h(z) = g(z + p) - p
        H_vals = []
        for g in G:
            h = lambda z, g=g, p=p: g(z + p) - p
            assert abs(h(0j)) < 1e-12
            u = h(1 + 0j)
            # Check h(z) = u * z for a random test point
            z_test = 1.23 - 0.77j
            assert abs(h(z_test) - u * z_test) < 1e-12
            H_vals.append(u)

        zeta, theta0 = verify_cyclic_S1(H_vals)
        print(f"  n={n:2d}, p={p.real:5.2f}{p.imag:+5.2f}i: disc centre err={abs(c_disc-p):.2e}, theta0={theta0:.6f} (2pi/n={2*math.pi/n:.6f})")

    # Uniqueness of disc centre witness in R^2
    for _ in range(10):
        p1 = rng.uniform(-5, 5) + 1j * rng.uniform(-5, 5)
        p2 = p1 + rng.uniform(0.1, 3.0) * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        R = rng.uniform(0.1, 5.0)
        w = p2 + R * (p2 - p1) / abs(p2 - p1)
        assert abs(euc_dist(w, p2) - R) < 1e-12
        assert euc_dist(w, p1) > R + 1e-9
    print("  Euclidean disc-centre uniqueness witness verified on 10 random pairs.")

    print("\n=== 2. Hyperbolic Plane H^2 (Poincare Disc) Verification ===")
    # 2a. Verify phi_p preserves infinitesimal metric and finite hyperbolic distance
    for _ in range(20):
        p = rng.uniform(0, 0.85) * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        z1 = rng.uniform(0, 0.85) * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        z2 = rng.uniform(0, 0.85) * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        assert abs(phi_p(p, p)) < 1e-15
        assert abs(phi_p_inv(p, phi_p(p, z1)) - z1) < 1e-14
        assert abs(hyp_dist(phi_p(p, z1), phi_p(p, z2)) - hyp_dist(z1, z2)) < 1e-12
        # Infinitesimal metric check: 2*|phi_p'(z)|/(1-|phi_p(z)|^2) == 2/(1-|z|^2)
        # Note: a 2nd-order central difference with h=1e-7 loses ~8-9 digits to
        # cancellation when |phi_p'(z1)| is small; verify both the exact analytic
        # derivative and a 4th-order central difference (h=1e-4, O(h^4) truncation,
        # O(eps/h) ~ 1e-12 roundoff).
        dphi_exact = (1.0 - abs(p) ** 2) / (1.0 - p.conjugate() * z1) ** 2
        h = 1e-4
        dphi_fd = (
            -phi_p(p, z1 + 2.0 * h)
            + 8.0 * phi_p(p, z1 + h)
            - 8.0 * phi_p(p, z1 - h)
            + phi_p(p, z1 - 2.0 * h)
        ) / (12.0 * h)
        assert abs(dphi_fd - dphi_exact) / abs(dphi_exact) < 1e-10
        denom = 1.0 - abs(phi_p(p, z1)) ** 2
        lhs_exact = 2.0 * abs(dphi_exact) / denom
        lhs_fd = 2.0 * abs(dphi_fd) / denom
        rhs = 2.0 / (1.0 - abs(z1) ** 2)
        assert abs(lhs_exact - rhs) / rhs < 1e-13
        assert abs(lhs_fd - rhs) / rhs < 1e-10
    print("  phi_p isometry property (infinitesimal metric + finite distance) verified on 20 random triples.")

    # 2b. Verify hyperbolic disc-centre uniqueness witness construction
    for _ in range(15):
        p1 = rng.uniform(0, 0.7) * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        p2 = rng.uniform(0, 0.7) * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        if abs(p1 - p2) < 1e-3:
            continue
        R = rng.uniform(0.1, 2.5)
        # Map p1 -> 0, p2 -> r > 0
        w0 = phi_p(p1, p2)
        rot = w0 / abs(w0)
        r = abs(w0)
        ell = 2.0 * math.atanh(r)
        assert abs(ell - hyp_dist(p1, p2)) < 1e-12
        u = math.tanh(0.5 * (ell + R))
        # Map back to original coordinates: w = phi_{p1}^{-1}(rot * u)
        w = phi_p_inv(p1, rot * u)
        d_p2_w = hyp_dist(p2, w)
        d_p1_w = hyp_dist(p1, w)
        assert abs(d_p2_w - R) < 1e-11, f"d(p2,w)={d_p2_w} != R={R}"
        assert abs(d_p1_w - (ell + R)) < 1e-11, f"d(p1,w)={d_p1_w} != ell+R={ell+R}"
        assert d_p1_w > R + 1e-6
    print("  Hyperbolic disc-centre uniqueness witness verified on 15 random pairs.")

    # 2c. Concrete finite subgroups G = phi_p^{-1} H_n phi_p <= Isom^+(D)
    hyp_cases = [
        (1, 0.4 + 0.3j, -0.2 + 0.5j),
        (2, 0.4 + 0.3j, -0.2 + 0.5j),
        (3, -0.5 + 0.4j, 0.3 - 0.1j),
        (4, 0.65 - 0.2j, 0.1 + 0.4j),
        (6, -0.3 - 0.6j, 0.4 + 0.2j),
        (9, 0.75j, -0.3 + 0.1j),
        (11, 0.5 + 0.5j, -0.4 - 0.3j),
    ]
    for n, p, x0 in hyp_cases:
        G = [
            lambda z, k=k, p=p, n=n: phi_p_inv(p, cmath.exp(2j * math.pi * k / n) * phi_p(p, z))
            for k in range(n)
        ]
        # Verify isometry and fixed point
        for g in G:
            assert abs(g(p) - p) < 1e-13
            assert abs(hyp_dist(g(x0), g(0j)) - hyp_dist(x0, 0j)) < 1e-12

        E = [g(x0) for g in G]
        c_hyp, r_hyp = smallest_enclosing_disc_hyp(E, init=0j)
        euc_bary = sum(E) / len(E)

        p_target = x0 if n == 1 else p
        assert abs(c_hyp - p_target) < 1e-10, f"Hyp disc centre mismatch: {c_hyp} vs {p_target}"
        if n > 1:
            # Show Euclidean barycentre is NOT equal to hyperbolic fixed point p!
            assert abs(euc_bary - p) > 1e-3, "Expected Euclidean barycentre to differ from hyperbolic centre!"
            assert abs(G[1](euc_bary) - euc_bary) > 1e-3

        # Conjugate by phi_{p_target} to fix 0
        H_vals = []
        for g in G:
            h = lambda z, g=g, pt=p_target: phi_p(pt, g(phi_p_inv(pt, z)))
            assert abs(h(0j)) < 1e-12
            # Determine rotation factor from h(0.3) / 0.3 and verify on another point
            u = h(0.3 + 0j) / 0.3
            assert abs(abs(u) - 1.0) < 1e-12
            z_test = -0.25 + 0.41j
            assert abs(h(z_test) - u * z_test) < 1e-12
            H_vals.append(u)

        zeta, theta0 = verify_cyclic_S1(H_vals)
        print(
            f"  n={n:2d}, p={p.real:5.2f}{p.imag:+5.2f}i: hyp disc err={abs(c_hyp-p_target):.2e}, "
            f"|euc_bary - p|={abs(euc_bary-p_target):.4f}, theta0={theta0:.6f}"
        )

    print("\n=== 3. Non-finiteness Sanity Check (Two Distinct Elliptic Centres in H^2) ===")
    # Product of two order-2 rotations about p1=0 and p2=0.5 is a hyperbolic translation!
    p1, p2 = 0.0 + 0j, 0.5 + 0j
    g1 = lambda z: -z
    g2 = lambda z: phi_p_inv(p2, -phi_p(p2, z))
    prod = lambda z: g2(g1(z))
    z = 0j
    dists = []
    for step in range(1, 6):
        z = prod(z)
        dists.append(hyp_dist(0j, z))
    # Distances grow linearly (step * 2 * rho(p1, p2)), confirming infinite order!
    expected_step = 2.0 * hyp_dist(p1, p2)
    for k, d in enumerate(dists, 1):
        assert abs(d - k * expected_step) < 1e-11
    print(f"  (rot_pi(0.5) o rot_pi(0))^k moves 0 by distances {[round(d, 4) for d in dists]} (linear growth -> infinite order)")

    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
