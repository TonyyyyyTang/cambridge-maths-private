#!/usr/bin/env python3
"""Independent verification for IB/2001/P4/q8F."""

import cmath
import math


def eval_mobius(a: complex, b: complex, c: complex, d: complex, z: complex) -> complex:
    return (a + b * z) / (c + d * z)


def winding_number_unit_circle(f, n: int = 2000) -> float:
    """Compute (1/(2*pi*i)) oint_{|z|=1} (f'(z)/f(z)) dz via argument increment."""
    total_dtheta = 0.0
    prev = f(1.0 + 0.0j)
    for k in range(1, n + 1):
        z = cmath.exp(2j * math.pi * k / n)
        curr = f(z)
        ratio = curr / prev
        total_dtheta += math.atan2(ratio.imag, ratio.real)
        prev = curr
    return total_dtheta / (2.0 * math.pi)


def main() -> None:
    # 1. Test a comprehensive set of SU(1,1) / U(1,1) Mobius transformations preserving S^1
    # Any Mobius map z -> (a + b z)/(c + d z) preserving S^1 has matrix proportional to
    # [[b, a], [d, c]] in U(1,1) (up to scalar), i.e., c = lambda * conj(b), d = lambda * conj(a)
    # with |lambda| = 1, OR swapped when mapping inside <-> outside (which is ALREADY covered by |a| > |b|!).
    test_cases = [
        # (A_true, psi_true, scale_b)
        (0.0 + 0.0j, 0.7, 2.0 - 1.0j),           # rotation (a = 0)
        (0.3 - 0.4j, -1.2, 0.5 + 1.5j),          # |A| < 1 (maps D -> D)
        (-0.8 + 0.2j, 2.9, -3.0j),               # |A| < 1
        (1.5 + 0.7j, 0.4, 1.2 + 0.3j),           # |A| > 1 (maps D -> exterior of D, still S^1 -> S^1!)
        (-2.1 - 1.3j, -2.5, -0.7 + 0.9j),        # |A| > 1
        (0.0 + 3.0j, math.pi, 4.0 + 0.0j),       # |A| > 1, purely imaginary A
    ]

    max_circle_err = 0.0
    max_form_err = 0.0
    max_coeff_err = 0.0

    for A_true, psi_true, b in test_cases:
        assert abs(A_true) != 1.0
        assert b != 0.0
        # Build unnormalized (a, b, c, d) from f(z) = e^{i*psi} (A + z) / (1 + conj(A) z)
        # Multiply top and bottom by b * e^{-i*psi} (Wait: top by b, bottom by b * e^{-i*psi})
        a = b * A_true
        c = b * cmath.exp(-1j * psi_true)
        d = b * cmath.exp(-1j * psi_true) * A_true.conjugate()

        assert abs(a * d - b * c) > 1e-12

        # Verify f maps S^1 onto S^1
        f = lambda z, a=a, b=b, c=c, d=d: eval_mobius(a, b, c, d, z)
        for k in range(200):
            th = 2.0 * math.pi * k / 200.0
            z = cmath.exp(1j * th)
            err = abs(abs(f(z)) - 1.0)
            max_circle_err = max(max_circle_err, err)
            assert err < 1e-13

        wn = winding_number_unit_circle(f)
        expected_wn = 1.0 if abs(A_true) < 1.0 else -1.0
        assert abs(wn - expected_wn) < 1e-9, f"Unexpected winding number {wn} vs {expected_wn}"

        # Now apply our proof's algebraic recovery from (a, b, c, d) alone:
        A = a / b
        C = c / b
        D = d / b

        # Check equations (1) and (2): |A|^2 + 1 = |C|^2 + |D|^2 and conj(A) = conj(C)*D
        eq1_err = abs((abs(A) ** 2 + 1.0) - (abs(C) ** 2 + abs(D) ** 2))
        eq2_err = abs(A.conjugate() - C.conjugate() * D)
        assert eq1_err < 1e-13 and eq2_err < 1e-13

        # Check factored consequence: |C| = 1, D = C * conj(A), |A| != 1
        c_err = abs(abs(C) - 1.0)
        d_err = abs(D - C * A.conjugate())
        max_coeff_err = max(max_coeff_err, c_err, d_err)
        assert c_err < 1e-13 and d_err < 1e-13
        assert abs(abs(A) - 1.0) > 1e-12

        # Reconstruct e^{i*psi} = 1/C = conj(C) and compare f(z) everywhere
        psi_rec = math.atan2((-C.imag), C.real)  # arg(conj(C))
        for z in [0.0j, 0.2 + 0.3j, -0.5 + 0.7j, 2.0 - 1.1j, cmath.exp(1.23j)]:
            if abs(1.0 + A.conjugate() * z) < 1e-6:
                continue
            f_orig = f(z)
            f_rec = cmath.exp(1j * psi_rec) * (A + z) / (1.0 + A.conjugate() * z)
            err_f = abs(f_orig - f_rec)
            max_form_err = max(max_form_err, err_f)
            assert err_f < 1e-13

    # 2. Verify degenerate branch |D| = 1, A = C*conj(D) => AD - C = 0 and f(z) = conj(D) (constant)
    for C in [0.0 + 0.0j, 0.4 - 1.2j, 2.5 + 0.1j]:
        D = cmath.exp(1j * 1.1)
        A = C * D.conjugate()
        assert abs(A * D - C) < 1e-14
        for z in [0.1 + 0.2j, -0.7 + 0.3j, 1.4 - 0.5j]:
            if abs(C + D * z) > 1e-6:
                val = (A + z) / (C + D * z)
                assert abs(val - D.conjugate()) < 1e-14

    # 3. Verify necessity of b != 0: f(z) = e^{i*psi}/z maps S^1 -> S^1 with winding -1
    f_inv = lambda z: cmath.exp(0.5j) / z
    for k in range(100):
        z = cmath.exp(2j * math.pi * k / 100.0)
        assert abs(abs(f_inv(z)) - 1.0) < 1e-15
    assert abs(winding_number_unit_circle(f_inv) - (-1.0)) < 1e-9

    print("IB/2001/P4/q8F verification PASSED")
    print(f"  max ||f(e^it)| - 1|          = {max_circle_err:.3e}")
    print(f"  max coefficient recovery err = {max_coeff_err:.3e}")
    print(f"  max reconstructed f(z) err   = {max_form_err:.3e}")
    print("  degenerate branch |D|=1 confirmed constant (ad = bc)")
    print("  b=0 counterexample f(z)=e^{i*psi}/z confirmed S^1 -> S^1")


if __name__ == "__main__":
    main()
