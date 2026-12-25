#!/usr/bin/env python3
"""Independent pure-Python verification for IB/2016/P3/q14F (Geometry)."""

import cmath
import math
import random

INF = None  # Sentinel for infinity in C U {infty}


def cross_ratio(z1, z2, z3, z4):
    """Cross-ratio [z1,z2,z3,z4] = T(z4) where T sends (z1,z2,z3) -> (0,1,infty)."""
    pts = [z1, z2, z3, z4]
    assert sum(p is INF for p in pts) <= 1, "Points must be distinct"
    if z1 is INF:
        return (z2 - z3) / (z4 - z3)
    if z2 is INF:
        return (z4 - z1) / (z4 - z3)
    if z3 is INF:
        return (z4 - z1) / (z2 - z1)
    if z4 is INF:
        return (z2 - z3) / (z2 - z1)
    return ((z4 - z1) * (z2 - z3)) / ((z4 - z3) * (z2 - z1))


def mobius_apply(M, z):
    a, b, c, d = M
    assert abs(a * d - b * c) > 1e-12
    if z is INF:
        return INF if abs(c) < 1e-14 else a / c
    den = c * z + d
    if abs(den) < 1e-14:
        return INF
    return (a * z + b) / den


def check_all_six_conventions():
    """Verify that among all 6 cross-ratio conventions, ONLY lambda = (z4-z1)(z2-z3)/((z4-z3)(z2-z1))
    satisfies all assertions of part (c) on anti-clockwise circular quadruples."""
    def six_conventions(z1, z2, z3, z4):
        lam = ((z4 - z1) * (z2 - z3)) / ((z4 - z3) * (z2 - z1))
        return {
            "f1 = lam = (z4-z1)(z2-z3)/((z4-z3)(z2-z1))": lam,
            "f2 = 1 - lam": 1 - lam,
            "f3 = 1 / lam": 1 / lam,
            "f4 = 1 / (1 - lam)": 1 / (1 - lam),
            "f5 = lam / (lam - 1)": lam / (lam - 1),
            "f6 = (lam - 1) / lam": (lam - 1) / lam,
        }

    # Test on (1, i, -1, -i) and a generic anti-clockwise quadruple on unit circle
    quads = [
        (1 + 0j, 1j, -1 + 0j, -1j),
        (cmath.exp(1j * 0.2), cmath.exp(1j * 1.1), cmath.exp(1j * 2.7), cmath.exp(1j * 5.0)),
    ]
    passing = set(six_conventions(*quads[0]).keys())
    for z1, z2, z3, z4 in quads:
        v1234 = six_conventions(z1, z2, z3, z4)
        v2134 = six_conventions(z2, z1, z3, z4)
        for name in list(passing):
            a = v1234[name]
            b = v2134[name]
            ok = (
                abs(a.imag) < 1e-12
                and a.real < 0
                and abs(b.imag) < 1e-12
                and b.real > 1
                and abs(abs(a) + 1.0 - abs(b)) < 1e-12
            )
            if not ok:
                passing.discard(name)

    assert passing == {"f1 = lam = (z4-z1)(z2-z3)/((z4-z3)(z2-z1))"}, f"Unexpected passing: {passing}"
    print("[PASS] Uniqueness of cross-ratio convention: only f1 satisfies part (c)")


def check_part_a():
    rng = random.Random(201614)

    def rand_c():
        return complex(rng.uniform(-5, 5), rng.uniform(-5, 5))

    max_inv_err = 0.0
    max_swap_err = 0.0

    # Finite quadruples + random Mobius transformations
    for _ in range(100):
        z1, z2, z3, z4 = rand_c(), rand_c(), rand_c(), rand_c()
        M = (rand_c(), rand_c(), rand_c(), rand_c())
        cr = cross_ratio(z1, z2, z3, z4)
        w1, w2, w3, w4 = (mobius_apply(M, z) for z in (z1, z2, z3, z4))
        cr_M = cross_ratio(w1, w2, w3, w4)
        max_inv_err = max(max_inv_err, abs(cr - cr_M))

        cr_swap = cross_ratio(z2, z1, z3, z4)
        max_swap_err = max(max_swap_err, abs(cr_swap - (1.0 - cr)))

    # Edge cases with infinity (both in input and produced by Mobius pole)
    for inf_pos in range(4):
        pts = [rand_c(), rand_c(), rand_c(), rand_c()]
        pts[inf_pos] = INF
        M = (rand_c(), rand_c(), rand_c(), rand_c())
        cr = cross_ratio(*pts)
        wpts = [mobius_apply(M, z) for z in pts]
        cr_M = cross_ratio(*wpts)
        max_inv_err = max(max_inv_err, abs(cr - cr_M))

        swapped = [pts[1], pts[0], pts[2], pts[3]]
        max_swap_err = max(max_swap_err, abs(cross_ratio(*swapped) - (1.0 - cr)))

    # Mobius map that sends one finite point to infinity (pole at z_k)
    for pole_pos in range(4):
        pts = [rand_c(), rand_c(), rand_c(), rand_c()]
        pole = pts[pole_pos]
        M = (1.0 + 2j, -3.0 + 1j, 1.0, -pole)  # maps pole -> INF
        cr = cross_ratio(*pts)
        wpts = [mobius_apply(M, z) for z in pts]
        assert wpts[pole_pos] is INF
        cr_M = cross_ratio(*wpts)
        max_inv_err = max(max_inv_err, abs(cr - cr_M))

    assert max_inv_err < 1e-11, f"Mobius invariance error: {max_inv_err}"
    assert max_swap_err < 1e-11, f"Swap identity error: {max_swap_err}"
    print(f"[PASS] Part (a): Mobius invariance (err={max_inv_err:.2e}), swap identity (err={max_swap_err:.2e})")


def check_part_b():
    rng = random.Random(201615)
    max_imag_circle = 0.0
    max_imag_line = 0.0

    # Random quadruples on circles
    for _ in range(100):
        c = complex(rng.uniform(-5, 5), rng.uniform(-5, 5))
        R = rng.uniform(0.2, 5.0)
        angles = [rng.uniform(0, 2 * math.pi) for _ in range(4)]
        pts = [c + R * cmath.exp(1j * th) for th in angles]
        cr = cross_ratio(*pts)
        max_imag_circle = max(max_imag_circle, abs(cr.imag) / max(1.0, abs(cr)))

    # Random quadruples on lines (both all finite and with INF)
    for _ in range(100):
        p0 = complex(rng.uniform(-5, 5), rng.uniform(-5, 5))
        d = cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        ts = [rng.uniform(-10, 10) for _ in range(4)]
        pts = [p0 + t * d for t in ts]
        cr = cross_ratio(*pts)
        max_imag_line = max(max_imag_line, abs(cr.imag) / max(1.0, abs(cr)))
        # Replace one with INF
        pts_inf = list(pts)
        pts_inf[rng.randrange(4)] = INF
        cr_inf = cross_ratio(*pts_inf)
        max_imag_line = max(max_imag_line, abs(cr_inf.imag) / max(1.0, abs(cr_inf)))

    # Non-concyclic check: 3 points on unit circle + 1 point strictly off the unit circle
    for r_off in [0.3, 0.7, 1.5, 2.5]:
        z1, z2, z3 = 1 + 0j, 1j, -1 + 0j
        z4 = r_off * cmath.exp(1j * 4.2)
        cr = cross_ratio(z1, z2, z3, z4)
        assert abs(cr.imag) > 1e-3, f"Expected non-real CR off circle, got {cr}"

    assert max_imag_circle < 1e-12
    assert max_imag_line < 1e-12
    print(f"[PASS] Part (b): Real CR on circles (max rel|Im|={max_imag_circle:.2e}) & lines (max rel|Im|={max_imag_line:.2e}), non-real off circline")


def check_part_c():
    rng = random.Random(201616)
    max_sine_err = 0.0
    max_abs_id_err = 0.0
    max_ptolemy_err = 0.0

    for _ in range(200):
        c = complex(rng.uniform(-10, 10), rng.uniform(-10, 10))
        R = rng.uniform(0.1, 10.0)
        base = rng.uniform(0, 2 * math.pi)
        # 4 strictly increasing gaps summing to < 2*pi
        gaps = [rng.uniform(0.05, 1.0) for _ in range(4)]
        total = sum(gaps)
        scale_factor = 2 * math.pi / total
        gaps = [g * scale_factor for g in gaps]
        th1 = base
        th2 = th1 + gaps[0]
        th3 = th2 + gaps[1]
        th4 = th3 + gaps[2]
        assert th1 < th2 < th3 < th4 < th1 + 2 * math.pi

        z1, z2, z3, z4 = (c + R * cmath.exp(1j * th) for th in (th1, th2, th3, th4))
        cr1 = cross_ratio(z1, z2, z3, z4)
        cr2 = cross_ratio(z2, z1, z3, z4)

        # Verify exact sine formula
        sine_formula = -(
            math.sin((th4 - th1) / 2.0) * math.sin((th3 - th2) / 2.0)
        ) / (
            math.sin((th4 - th3) / 2.0) * math.sin((th2 - th1) / 2.0)
        )
        max_sine_err = max(max_sine_err, abs(cr1 - sine_formula))

        # Check sign & > 1
        assert abs(cr1.imag) < 1e-11 and cr1.real < 0
        assert abs(cr2.imag) < 1e-11 and cr2.real > 1

        # Check |[z1,z2,z3,z4]| + 1 = |[z2,z1,z3,z4]|
        max_abs_id_err = max(max_abs_id_err, abs(abs(cr1) + 1.0 - abs(cr2)))

        # Check Ptolemy's relation
        lhs = abs(z1 - z3) * abs(z2 - z4)
        rhs = abs(z1 - z2) * abs(z3 - z4) + abs(z2 - z3) * abs(z4 - z1)
        max_ptolemy_err = max(max_ptolemy_err, abs(lhs - rhs))

    assert max_sine_err < 1e-10
    assert max_abs_id_err < 1e-10
    assert max_ptolemy_err < 1e-10
    print(
        f"[PASS] Part (c): 200 random cyclic 4-gons: sine formula err={max_sine_err:.2e}, "
        f"abs identity err={max_abs_id_err:.2e}, Ptolemy err={max_ptolemy_err:.2e}"
    )


if __name__ == "__main__":
    check_all_six_conventions()
    check_part_a()
    check_part_b()
    check_part_c()
    print("ALL CHECKS PASSED FOR IB/2016/P3/q14F")
