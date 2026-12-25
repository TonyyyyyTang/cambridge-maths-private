#!/usr/bin/env python3
"""Independent computational verification for IB/2004/P4/q2F.

Pure Python 3.13 verification (no third-party dependencies):
  - Polynomial arithmetic and Rabin irreducibility testing over F_q[x].
  - Part (i): x^5 + 5x + 5 — verifies Eisenstein at p=5 AND independent irreducibility mod q.
  - Part (ii): x^3 - 4x + 1 — verifies rational root exclusion (f(1), f(-1)), exhaustive rational
    root search, independent irreducibility over F_3[x], and non-existence of Eisenstein shifts.
  - Part (iii): Phi_p(x) = x^{p-1} + ... + x + 1 for primes p = 2..23 — verifies (x-1)Phi_p(x) = x^p - 1,
    exact expansion of Phi_p(y+1) = sum_{j=0}^{p-1} C(p, j+1) y^j, Eisenstein conditions at p,
    and independent irreducibility of Phi_p(x) mod q for a prime primitive root q mod p.
  - Counterexamples verifying necessity of key hypotheses in Gauss's lemma / Eisenstein's criterion.
"""

from fractions import Fraction
import math


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for d in range(2, math.isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def prime_factors(n: int) -> list[int]:
    factors = []
    d = 2
    x = n
    while d * d <= x:
        if x % d == 0:
            factors.append(d)
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        factors.append(x)
    return factors


# --- Polynomials over Z (lists of ints [a_0, a_1, ..., a_d]) ---

def poly_trim_z(p: list[int]) -> list[int]:
    q = list(p)
    while q and q[-1] == 0:
        q.pop()
    return q


def poly_mul_z(a: list[int], b: list[int]) -> list[int]:
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return poly_trim_z(res)


def poly_shift_z(a: list[int], c: int) -> list[int]:
    """Return a(y + c) in Z[y]."""
    res: list[int] = []
    # Horner's method: a(y+c)
    for coeff in reversed(a):
        res = poly_mul_z(res, [c, 1]) if res else []
        if not res:
            res = [coeff]
        else:
            res[0] += coeff
        res = poly_trim_z(res)
    return res


def poly_eval_frac(a: list[int], x: Fraction) -> Fraction:
    val = Fraction(0)
    for coeff in reversed(a):
        val = val * x + coeff
    return val


def check_eisenstein(a: list[int], p: int) -> bool:
    """Return True iff polynomial a in Z[x] of degree >= 1 satisfies Eisenstein at prime p."""
    a = poly_trim_z(a)
    if not is_prime(p) or len(a) < 2:
        return False
    if a[-1] % p == 0:
        return False
    if any(coeff % p != 0 for coeff in a[:-1]):
        return False
    if a[0] % (p * p) == 0:
        return False
    return True


# --- Polynomials over F_q (q prime) ---

def fp_trim(a: list[int], q: int) -> list[int]:
    res = [c % q for c in a]
    while res and res[-1] == 0:
        res.pop()
    return res


def fp_sub(a: list[int], b: list[int], q: int) -> list[int]:
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % q for i in range(n)]
    return fp_trim(res, q)


def fp_mul(a: list[int], b: list[int], q: int) -> list[int]:
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] = (res[i + j] + ai * bj) % q
    return fp_trim(res, q)


def fp_mod(a: list[int], m: list[int], q: int) -> list[int]:
    r = fp_trim(a, q)
    m = fp_trim(m, q)
    assert m, "division by zero polynomial"
    inv_lc = pow(m[-1], -1, q)
    dm = len(m) - 1
    while len(r) - 1 >= dm:
        factor = (r[-1] * inv_lc) % q
        shift = len(r) - len(m)
        for i, mi in enumerate(m):
            r[shift + i] = (r[shift + i] - factor * mi) % q
        r = fp_trim(r, q)
    return r


def fp_gcd(a: list[int], b: list[int], q: int) -> list[int]:
    a = fp_trim(a, q)
    b = fp_trim(b, q)
    while b:
        a, b = b, fp_mod(a, b, q)
    if a:
        inv_lc = pow(a[-1], -1, q)
        a = [(c * inv_lc) % q for c in a]
    return a


def fp_powmod(base: list[int], exp: int, mod: list[int], q: int) -> list[int]:
    res = [1]
    b = fp_mod(base, mod, q)
    e = exp
    while e > 0:
        if e & 1:
            res = fp_mod(fp_mul(res, b, q), mod, q)
        b = fp_mod(fp_mul(b, b, q), mod, q)
        e >>= 1
    return res


def is_irreducible_fp(poly: list[int], q: int) -> bool:
    """Rabin's irreducibility test over F_q[x] (q prime)."""
    f = fp_trim(poly, q)
    d = len(f) - 1
    if d <= 0:
        return False
    if d == 1:
        return True
    x = [0, 1]
    # Check gcd(f, x^{q^{d/r}} - x) == 1 for every prime r | d
    for r in prime_factors(d):
        # Compute x^{q^{d/r}} mod f via repeated q-th powers
        h = list(x)
        for _ in range(d // r):
            h = fp_powmod(h, q, f, q)
        g = fp_gcd(f, fp_sub(h, x, q), q)
        if len(g) > 1:
            return False
    # Check x^{q^d} == x (mod f)
    h = list(x)
    for _ in range(d):
        h = fp_powmod(h, q, f, q)
    return fp_sub(h, x, q) == []


def find_prime_primitive_root(p: int) -> int:
    """Find smallest prime q != p that is a primitive root modulo p."""
    if p == 2:
        return 3
    phi = p - 1
    factors = prime_factors(phi)
    q = 2
    while True:
        if q != p and is_prime(q):
            if all(pow(q, phi // r, p) != 1 for r in factors):
                return q
        q += 1


def main() -> None:
    print("=== Computational Verification for IB/2004/P4/q2F ===")

    # --- Part (i): x^5 + 5x + 5 ---
    f1 = [5, 5, 0, 0, 0, 1]
    assert check_eisenstein(f1, 5), "Part (i): Eisenstein at p=5 failed"
    # Independent check: find smallest prime q where f1 is irreducible in F_q[x]
    q1 = next(q for q in range(2, 100) if is_prime(q) and is_irreducible_fp(f1, q))
    assert is_irreducible_fp(f1, q1)
    print(f"[PASS] (i)  x^5 + 5x + 5: Eisenstein holds at p=5; independently irreducible in F_{q1}[x].")

    # --- Part (ii): x^3 - 4x + 1 ---
    f2 = [1, -4, 0, 1]
    assert poly_eval_frac(f2, Fraction(1)) == -2
    assert poly_eval_frac(f2, Fraction(-1)) == 4
    # Exhaustive rational root check for small fractions
    for num in range(-50, 51):
        for den in range(1, 51):
            assert poly_eval_frac(f2, Fraction(num, den)) != 0
    # Independent mod-q check: reducible mod 2, irreducible mod 3
    assert not is_irreducible_fp(f2, 2), "Expected reducible mod 2"
    assert fp_mod(f2, [1, 1], 2) == []  # (x + 1) | (x^3 + 1) mod 2
    assert is_irreducible_fp(f2, 3), "Expected irreducible mod 3"
    # Verify no integer shift |c| <= 100 satisfies Eisenstein
    primes_small = [p for p in range(2, 100) if is_prime(p)]
    for c in range(-100, 101):
        shifted = poly_shift_z(f2, c)
        for p in primes_small:
            assert not check_eisenstein(shifted, p)
    print(
        "[PASS] (ii) x^3 - 4x + 1: f(1) = -2 != 0, f(-1) = 4 != 0; "
        "no rational roots (checked |num|, den <= 50); "
        "independently irreducible in F_3[x] (reducible in F_2[x]); "
        "no Eisenstein shift for |c| <= 100."
    )

    # --- Part (iii): Phi_p(x) = x^{p-1} + ... + x + 1 ---
    test_primes = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    for p in test_primes:
        phi_p = [1] * p  # 1 + x + ... + x^{p-1}
        # Verify (x - 1) Phi_p(x) == x^p - 1
        prod = poly_mul_z([-1, 1], phi_p)
        expected_xp_minus_1 = [-1] + [0] * (p - 1) + [1]
        assert prod == expected_xp_minus_1

        # Shift y = x - 1 -> g(y) = Phi_p(y + 1)
        g_y = poly_shift_z(phi_p, 1)
        expected_g = [math.comb(p, j + 1) for j in range(p)]
        assert g_y == expected_g, f"Mismatch for p={p}: {g_y} vs {expected_g}"

        # Verify binomial divisibility & Eisenstein conditions directly
        assert g_y[-1] == 1 and g_y[-1] % p != 0
        for j in range(p - 1):
            assert g_y[j] % p == 0
        assert g_y[0] == p and g_y[0] % (p * p) != 0
        assert check_eisenstein(g_y, p)

        # Independent irreducibility check mod q (q a prime primitive root mod p)
        q = find_prime_primitive_root(p)
        assert is_irreducible_fp(phi_p, q), f"Phi_{p} failed irreducibility mod {q}"

    print(
        f"[PASS] (iii) Phi_p(x) for p in {test_primes}: "
        "verified (x-1)Phi_p(x)=x^p-1, exact shift Phi_p(y+1)=sum C(p,j+1)y^j, "
        "Eisenstein at p, and independent irreducibility over F_q[x] (primitive root q mod p)."
    )

    # --- Hypothesis-necessity sanity checks ---
    # 1. Non-primitive Eisenstein polynomial: 3x^2 + 6x + 6 satisfies Eisenstein at p=2,
    #    is irreducible in Q[x], but reducible in Z[x] (= 3 * (x^2 + 2x + 2)).
    f_nonprim = [6, 6, 3]
    assert check_eisenstein(f_nonprim, 2)
    assert math.gcd(*f_nonprim) == 3  # not primitive -> reducible in Z[x]
    assert is_irreducible_fp([2, 2, 1], 3)  # x^2 + 2x + 2 irreducible mod 3 -> irreducible in Q[x]

    # 2. Composite m = 4 fails Eisenstein conclusion on x^2 - 4 = (x - 2)(x + 2):
    f_comp = [-4, 0, 1]
    assert f_comp[-1] % 4 != 0 and f_comp[1] % 4 == 0 and f_comp[0] % 4 == 0 and f_comp[0] % 16 != 0
    assert poly_mul_z([-2, 1], [2, 1]) == f_comp
    print(
        "[PASS] Hypothesis checks: 3(x^2+2x+2) shows Eisenstein without primitivity gives "
        "irreducibility in Q[x] but not Z[x]; x^2-4=(x-2)(x+2) shows primality of p is essential."
    )
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
