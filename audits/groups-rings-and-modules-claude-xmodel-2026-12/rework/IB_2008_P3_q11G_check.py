#!/usr/bin/env python3
"""Computational verification for IB/2008/P3/q11G (pure Python 3.13)."""

from fractions import Fraction
import math


# ---------------------------------------------------------------------------
# Part A: R = Z[sqrt(-7)]
# Elements represented as pairs (a, b) meaning a + b*sqrt(-7).
# ---------------------------------------------------------------------------

def r_mul(z1, z2):
    a, b = z1
    c, d = z2
    return (a * c - 7 * b * d, a * d + b * c)


def r_norm(z):
    a, b = z
    return a * a + 7 * b * b


def check_Z_sqrt_neg7():
    # 1. Check multiplicativity of norm on a grid
    for a in range(-5, 6):
        for b in range(-5, 6):
            for c in range(-5, 6):
                for d in range(-5, 6):
                    z1, z2 = (a, b), (c, d)
                    assert r_norm(r_mul(z1, z2)) == r_norm(z1) * r_norm(z2)

    # 2. Classify elements of norm 1, 2, 4 exhaustively
    # Since a^2 + 7b^2 <= 4 implies |a| <= 2 and |b| == 0, checking up to 50 is huge overkill.
    norm_1 = []
    norm_2 = []
    norm_4 = []
    for a in range(-50, 51):
        for b in range(-50, 51):
            n = r_norm((a, b))
            if n == 1:
                norm_1.append((a, b))
            elif n == 2:
                norm_2.append((a, b))
            elif n == 4:
                norm_4.append((a, b))

    assert sorted(norm_1) == [(-1, 0), (1, 0)], f"Unexpected norm 1: {norm_1}"
    assert norm_2 == [], f"Unexpected norm 2: {norm_2}"
    assert sorted(norm_4) == [(-2, 0), (2, 0)], f"Unexpected norm 4: {norm_4}"

    # 3. Check the ring homomorphism phi(a + b*sqrt(-7)) = (a + b) mod 2
    def phi(z):
        return (z[0] + z[1]) % 2

    for a in range(-6, 7):
        for b in range(-6, 7):
            for c in range(-6, 7):
                for d in range(-6, 7):
                    z1, z2 = (a, b), (c, d)
                    z_sum = (a + c, b + d)
                    assert phi(z_sum) == (phi(z1) + phi(z2)) % 2
                    assert phi(r_mul(z1, z2)) == (phi(z1) * phi(z2)) % 2

    # Both generators 2 = (2, 0) and 1 + sqrt(-7) = (1, 1) lie in ker(phi), while 1 = (1, 0) does not.
    assert phi((2, 0)) == 0
    assert phi((1, 1)) == 0
    assert phi((1, 0)) == 1

    # 4. Check non-unique factorization witness: 2^3 = 8 = (1 + sqrt(-7))(1 - sqrt(-7))
    assert r_mul((1, 1), (1, -1)) == (8, 0)
    assert r_mul(r_mul((2, 0), (2, 0)), (2, 0)) == (8, 0)
    # 2 does not divide 1 +- sqrt(-7) in Z[sqrt(-7)]
    assert (1 % 2 != 0)  # real part of (1 +- sqrt(-7))/2 is 1/2 not in Z

    print("Part A (Z[sqrt(-7)]): ALL CHECKS PASSED")
    print(f"  norm-1 elements: {sorted(norm_1)}")
    print(f"  norm-2 elements: {norm_2}")
    print(f"  norm-4 elements: {sorted(norm_4)}")
    print("  ker(phi) contains (2, 0) and (1, 1) but not (1, 0); 2*2*2 = (1+sqrt(-7))*(1-sqrt(-7)) = 8.")


# ---------------------------------------------------------------------------
# Part B: S = Z[omega], omega = (1 + sqrt(-7))/2, omega^2 = omega - 2
# Elements represented as pairs (a, b) meaning a + b*omega.
# ---------------------------------------------------------------------------

def s_add(z1, z2):
    return (z1[0] + z2[0], z1[1] + z2[1])


def s_sub(z1, z2):
    return (z1[0] - z2[0], z1[1] - z2[1])


def s_mul(z1, z2):
    a, b = z1
    c, d = z2
    # (a + b*w)(c + d*w) = ac + (ad + bc)*w + bd*(w - 2)
    return (a * c - 2 * b * d, a * d + b * c + b * d)


def s_conj(z):
    # conj(a + b*w) = a + b*(1 - w) = (a + b) - b*w
    a, b = z
    return (a + b, -b)


def s_norm(z):
    a, b = z
    return a * a + a * b + 2 * b * b


def nearest_int(q: Fraction) -> int:
    """Return an integer n with |q - n| <= 1/2 (exact Fraction arithmetic)."""
    # floor(q + 1/2) satisfies q - 1/2 < n <= q + 1/2, hence |q - n| <= 1/2.
    return math.floor(q + Fraction(1, 2))


def s_divmod(alpha, beta):
    """
    Euclidean division in Z[(1 + sqrt(-7))/2] using the two-step rounding proof.
    Given alpha, beta in S with beta != 0, compute alpha/beta = x + y*omega
    (x, y in Q). Since Re(w) = x + y/2 and Im(w) = (sqrt(7)/2)*y:
      1. Choose n = nearest_int(y), so |y - n| <= 1/2.
      2. Choose m = nearest_int(x + (y - n)/2), so |Re(w - (m + n*omega))| <= 1/2.
    Set q = (m, n) and r = alpha - q*beta.
    """
    assert beta != (0, 0)
    nb = s_norm(beta)
    num = s_mul(alpha, s_conj(beta))
    x = Fraction(num[0], nb)
    y = Fraction(num[1], nb)

    n = nearest_int(y)
    m = nearest_int(x + (y - n) / 2)
    q = (m, n)
    r = s_sub(alpha, s_mul(q, beta))
    return q, r


def s_gcd_bezout(a, b):
    """Extended Euclidean algorithm in S returning (g, u, v) with u*a + v*b = g."""
    old_r, r = a, b
    old_u, u = (1, 0), (0, 0)
    old_v, v = (0, 0), (1, 0)
    while r != (0, 0):
        q, rem = s_divmod(old_r, r)
        old_r, r = r, rem
        old_u, u = u, s_sub(old_u, s_mul(q, u))
        old_v, v = v, s_sub(old_v, s_mul(q, v))
    return old_r, old_u, old_v


def check_Z_omega():
    # 1. Verify omega^2 = omega - 2 and norm identity z * conj(z) = (N(z), 0)
    omega = (0, 1)
    assert s_mul(omega, omega) == (-2, 1)
    assert s_mul(omega, s_conj(omega)) == (2, 0)
    assert s_add(omega, s_conj(omega)) == (1, 0)

    for a in range(-6, 7):
        for b in range(-6, 7):
            z = (a, b)
            prod = s_mul(z, s_conj(z))
            assert prod == (s_norm(z), 0)
            if z == (0, 0):
                assert s_norm(z) == 0
            else:
                assert s_norm(z) >= 1

    # 2. Verify multiplicativity and monotonicity N(z) <= N(zw)
    for a in range(-4, 5):
        for b in range(-4, 5):
            for c in range(-4, 5):
                for d in range(-4, 5):
                    z, w = (a, b), (c, d)
                    assert s_norm(s_mul(z, w)) == s_norm(z) * s_norm(w)
                    if z != (0, 0) and w != (0, 0):
                        assert s_norm(z) <= s_norm(s_mul(z, w))

    # 3. Exhaustive check of Euclidean division over a large grid
    bound = Fraction(11, 16)
    max_ratio = Fraction(0, 1)
    max_pair = None
    tested = 0
    for a in range(-6, 7):
        for b in range(-6, 7):
            for c in range(-4, 5):
                for d in range(-4, 5):
                    if c == 0 and d == 0:
                        continue
                    alpha, beta = (a, b), (c, d)
                    q, r = s_divmod(alpha, beta)
                    assert s_add(s_mul(q, beta), r) == alpha
                    nr, nb = s_norm(r), s_norm(beta)
                    ratio = Fraction(nr, nb)
                    assert nr < nb, f"Failed: alpha={alpha}, beta={beta}, q={q}, r={r}"
                    assert ratio <= bound, f"Bound exceeded: {ratio} > {bound}"
                    if ratio > max_ratio:
                        max_ratio = ratio
                        max_pair = (alpha, beta, q, r)
                    tested += 1

    # 4. Also check why naive coordinatewise rounding of (x, y) in x + y*omega fails at w = 1/2 + 1/2*omega
    # alpha = 1 + omega = (1, 1), beta = 2 = (2, 0) => alpha/beta = 1/2 + (1/2)*omega
    # Naive rounding to q = (0, 0) gives r = (1, 1) with N(r) = 4 == N(beta)!
    assert s_norm((1, 1)) == s_norm((2, 0)) == 4
    q_good, r_good = s_divmod((1, 1), (2, 0))
    assert s_add(s_mul(q_good, (2, 0)), r_good) == (1, 1)
    assert s_norm(r_good) < s_norm((2, 0))

    # 5. Test extended Euclidean algorithm in S on representative pairs, including (2, 1 + sqrt(-7)) = ((2, 0), (0, 2))
    sample_pairs = [
        ((2, 0), (0, 2)),      # 2 and 1 + sqrt(-7) = 2*omega
        ((1, 1), (2, -1)),
        ((5, 3), (2, 4)),
        ((7, 0), (1, 2)),
        ((11, -5), (3, 7)),
    ]
    for a, b in sample_pairs:
        g, u, v = s_gcd_bezout(a, b)
        assert s_add(s_mul(u, a), s_mul(v, b)) == g
        # Verify g divides both a and b
        _, ra = s_divmod(a, g)
        _, rb = s_divmod(b, g)
        assert ra == (0, 0) and rb == (0, 0)

    # Specifically in S, 2 = omega * (1 - omega), both of norm 2!
    assert s_mul((0, 1), (1, -1)) == (2, 0)
    assert s_norm((0, 1)) == 2 and s_norm((1, -1)) == 2

    print("Part B (Z[(1 + sqrt(-7))/2]): ALL CHECKS PASSED")
    print(f"  Division tests passed: {tested}")
    print(f"  Max observed N(r)/N(beta): {max_ratio} ({float(max_ratio):.4f}) <= 11/16 ({float(bound):.4f}) < 1")
    print(f"  Achieved at alpha={max_pair[0]}, beta={max_pair[1]}, q={max_pair[2]}, r={max_pair[3]}")
    print(f"  Pitfall check alpha=(1,1), beta=(2,0): our divmod gives q={q_good}, r={r_good}, N(r)={s_norm(r_good)} < N(beta)={s_norm((2,0))}")
    print("  Factorization of 2 in S: 2 = omega * (1 - omega), each of norm 2.")


if __name__ == "__main__":
    check_Z_sqrt_neg7()
    check_Z_omega()
