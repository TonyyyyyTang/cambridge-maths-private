#!/usr/bin/env python3
"""
Computational verification for IB/2025/P2/q9E (Groups, Rings and Modules).
Pure Python 3.13 (no third-party dependencies).

Verifies parts (b), (c), and (d) across three distinct Euclidean domains:
  1. Z (rational integers)
  2. F_2[x] (polynomials over F_2)
  3. Z[i] (Gaussian integers)
and verifies a non-PID counterexample in Z[x] showing why the PID hypothesis
is essential for part (b)(i).
"""

import math
from itertools import product


# ============================================================================
# 1. R = Z
# ============================================================================

def check_Z_part_b():
    print("=== 1A. R = Z: Part (b) exhaustive checks ===")
    for p in (2, 3, 5, 7):
        for e in (1, 2, 3, 4):
            mod = p ** e
            units = set()
            nilpotents = set()
            for a in range(mod):
                phi_a = a % p
                # Check if a is a unit in Z/(p^e)
                is_unit = any((a * b) % mod == 1 for b in range(mod))
                # Check if a is nilpotent in Z/(p^e)
                is_nilpotent = any(pow(a, m, mod) == 0 for m in range(1, mod + 1))

                assert is_unit == (phi_a != 0), f"Unit mismatch for p={p}, e={e}, a={a}"
                assert is_nilpotent == (phi_a == 0), f"Nilpotent mismatch for p={p}, e={e}, a={a}"
                if is_nilpotent:
                    assert pow(a, e, mod) == 0, f"Expected a^e=0 for p={p}, e={e}, a={a}"
                assert is_unit != is_nilpotent, "Units and nilpotents must partition Z/(p^e)"

                if is_unit:
                    units.add(a)
                else:
                    nilpotents.add(a)

            assert len(units) == (p - 1) * (p ** (e - 1))
            assert len(nilpotents) == p ** (e - 1)
    print("PASS: All (p, e) in {2,3,5,7} x {1,2,3,4} verified exhaustively.")


def check_Z_parts_cd():
    print("=== 1B. R = Z: Parts (c) and (d) exhaustive checks ===")
    cases = [
        [(2, 3), (3, 2)],          # I = (72), d = 6
        [(2, 2), (3, 1), (5, 2)],  # I = (300), d = 30
        [(3, 2), (5, 1), (7, 1)],  # I = (315), d = 105
        [(5, 1), (11, 1)],         # I = (55), d = 55 (e_i = 1 edge case)
    ]
    for factors in cases:
        M = math.prod(p ** e for p, e in factors)
        d = math.prod(p for p, _ in factors)
        primes = [p for p, _ in factors]

        # CRT bijection check
        crt_images = set()
        for x in range(M):
            crt_images.add(tuple(x % (p ** e) for p, e in factors))
        assert len(crt_images) == M, "CRT map not bijective"

        # Part (c): units in Z/(M)
        units_I = {x for x in range(M) if math.gcd(x, M) == 1}
        units_I_by_primes = {x for x in range(M) if all(x % p != 0 for p in primes)}
        # Direct multiplication check (for small enough M)
        units_I_direct = {x for x in range(M) if any((x * y) % M == 1 for y in range(M))}
        assert units_I == units_I_by_primes == units_I_direct

        # Part (d): units in Z/(d) and surjectivity of pi*: (Z/I)* -> (Z/(d))*
        units_d = {x for x in range(d) if any((x * y) % d == 1 for y in range(d))}
        images = {x % d for x in units_I}
        assert images == units_d, f"Surjectivity failed for M={M}, d={d}"

        # Stronger check: EVERY preimage in Z/I of a unit in Z/(d) is a unit in Z/I
        preimages_of_units_d = {x for x in range(M) if (x % d) in units_d}
        assert preimages_of_units_d == units_I

        expected_ker_size = M // d
        assert len(units_I) == len(units_d) * expected_ker_size
        print(
            f"  I=({M}), d={d}: |(Z/I)*|={len(units_I)}, |(Z/(d))*|={len(units_d)}, "
            f"|ker(pi*)|={expected_ker_size} -- OK"
        )


# ============================================================================
# 2. R = F_2[x] (Polynomials over F_2 represented as bitmasks)
# ============================================================================

def f2_mul(a: int, b: int) -> int:
    res = 0
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        b >>= 1
    return res


def f2_divmod(a: int, b: int) -> tuple[int, int]:
    assert b != 0
    deg_b = b.bit_length() - 1
    q = 0
    r = a
    while r and (r.bit_length() - 1) >= deg_b:
        shift = (r.bit_length() - 1) - deg_b
        q ^= 1 << shift
        r ^= b << shift
    return q, r


def f2_mod(a: int, m: int) -> int:
    return f2_divmod(a, m)[1]


def f2_pow_mod(a: int, k: int, m: int) -> int:
    res = 1
    base = f2_mod(a, m)
    while k:
        if k & 1:
            res = f2_mod(f2_mul(res, base), m)
        base = f2_mod(f2_mul(base, base), m)
        k >>= 1
    return res


def f2_is_irreducible(p: int) -> bool:
    deg = p.bit_length() - 1
    if deg <= 0:
        return False
    for d in range(1, deg // 2 + 1):
        for poly in range(1 << d, 1 << (d + 1)):
            if f2_mod(p, poly) == 0:
                return False
    return True


def check_F2x():
    print("=== 2. R = F_2[x]: Parts (b), (c), (d) exhaustive checks ===")
    # Irreducibles in F_2[x]:
    # p1 = x (0b10), p2 = x + 1 (0b11), p3 = x^2 + x + 1 (0b111)
    p1, p2, p3 = 0b10, 0b11, 0b111
    for p in (p1, p2, p3):
        assert f2_is_irreducible(p)

    # Part (b) for p = x^2 + x + 1, e = 2 (deg 4 => 16 elements)
    p = p3
    e = 2
    pe = f2_mul(p, p)
    size = 1 << (pe.bit_length() - 1)
    for a in range(size):
        phi_a = f2_mod(a, p)
        is_unit = any(f2_mod(f2_mul(a, b), pe) == 1 for b in range(size))
        is_nilp = any(f2_pow_mod(a, m, pe) == 0 for m in range(1, size + 1))
        assert is_unit == (phi_a != 0)
        assert is_nilp == (phi_a == 0)
        if is_nilp:
            assert f2_pow_mod(a, e, pe) == 0
    print(f"  Part (b) for F_2[x]/((x^2+x+1)^2) (size {size}): OK")

    # Parts (c) and (d) for I = (x^2 * (x+1)^2 * (x^2+x+1)), deg 6 => 64 elements
    # d = x * (x+1) * (x^2+x+1), deg 4 => 16 elements
    factors = [(p1, 2), (p2, 2), (p3, 1)]
    gen_I = 1
    gen_d = 1
    for pi, ei in factors:
        gen_d = f2_mul(gen_d, pi)
        for _ in range(ei):
            gen_I = f2_mul(gen_I, pi)

    size_I = 1 << (gen_I.bit_length() - 1)
    size_d = 1 << (gen_d.bit_length() - 1)

    # CRT bijection check
    crt_mods = []
    for pi, ei in factors:
        pe_i = 1
        for _ in range(ei):
            pe_i = f2_mul(pe_i, pi)
        crt_mods.append(pe_i)
    crt_images = {tuple(f2_mod(a, m) for m in crt_mods) for a in range(size_I)}
    assert len(crt_images) == size_I

    units_I = {a for a in range(size_I) if any(f2_mod(f2_mul(a, b), gen_I) == 1 for b in range(size_I))}
    units_I_pred = {a for a in range(size_I) if all(f2_mod(a, pi) != 0 for pi, _ in factors)}
    assert units_I == units_I_pred

    units_d = {a for a in range(size_d) if any(f2_mod(f2_mul(a, b), gen_d) == 1 for b in range(size_d))}
    units_d_pred = {a for a in range(size_d) if all(f2_mod(a, pi) != 0 for pi, _ in factors)}
    assert units_d == units_d_pred

    images = {f2_mod(a, gen_d) for a in units_I}
    assert images == units_d
    # Expected unit counts:
    # |(F_2[x]/(x^2))*| = 2*(2-1)=2, |((x+1)^2)*| = 2, |(x^2+x+1)*| = 4-1=3 => total 12
    # |(F_2[x]/(d))*| = 1*1*3 = 3
    assert len(units_I) == 12 and len(units_d) == 3
    print(
        f"  Parts (c),(d) for I=(x^2(x+1)^2(x^2+x+1)) (size {size_I}), d (size {size_d}): "
        f"|(R/I)*|={len(units_I)}, |(R/(d))*|={len(units_d)} -- OK"
    )


# ============================================================================
# 3. R = Z[i] (Gaussian integers)
# ============================================================================

def gi_norm(z: tuple[int, int]) -> int:
    return z[0] * z[0] + z[1] * z[1]


def gi_add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] + b[0], a[1] + b[1])


def gi_sub(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] - b[0], a[1] - b[1])


def gi_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def gi_divides(d: tuple[int, int], a: tuple[int, int]) -> bool:
    """Return True iff d | a in Z[i]."""
    nd = gi_norm(d)
    assert nd > 0
    # a * conj(d)
    re = a[0] * d[0] + a[1] * d[1]
    im = a[1] * d[0] - a[0] * d[1]
    return (re % nd == 0) and (im % nd == 0)


def gi_quotient_ring_elements(m: tuple[int, int]) -> list[tuple[int, int]]:
    """
    Find a complete set of representatives for Z[i]/(m) of size N(m).
    Since m = (u, v), (m) is the lattice spanned by (u, v) and (-v, u),
    which has covolume u^2 + v^2 = N(m).
    We reduce modulo m using Euclidean division (nearest Gaussian integer)
    and collect distinct coset representatives.
    """
    nm = gi_norm(m)
    reps: list[tuple[int, int]] = []
    # Bound box large enough to hit every coset
    bound = int(math.isqrt(nm)) + 2
    for x in range(-bound, bound + 1):
        for y in range(-bound, bound + 1):
            z = (x, y)
            if not any(gi_divides(m, gi_sub(z, r)) for r in reps):
                reps.append(z)
                if len(reps) == nm:
                    return reps
    assert len(reps) == nm, f"Expected {nm} reps, found {len(reps)}"
    return reps


def gi_reduce_to_rep(z: tuple[int, int], m: tuple[int, int], reps: list[tuple[int, int]]) -> int:
    for idx, r in enumerate(reps):
        if gi_divides(m, gi_sub(z, r)):
            return idx
    raise RuntimeError("No representative found")


def check_Zi():
    print("=== 3. R = Z[i]: Parts (b), (c), (d) exhaustive checks ===")
    # Gaussian primes: p1 = 1 + i (norm 2), p2 = 2 + i (norm 5)
    p1 = (1, 1)
    p2 = (2, 1)
    # Check p1 and p2 are non-associated (norms differ: 2 != 5)
    assert gi_norm(p1) == 2 and gi_norm(p2) == 5

    # Part (b): p = 1 + i, e = 3 => p^3 = -2 + 2i, norm 8
    p1_3 = gi_mul(gi_mul(p1, p1), p1)
    reps_p1_3 = gi_quotient_ring_elements(p1_3)
    idx_one = gi_reduce_to_rep((1, 0), p1_3, reps_p1_3)
    idx_zero = gi_reduce_to_rep((0, 0), p1_3, reps_p1_3)

    for a in reps_p1_3:
        in_p = gi_divides(p1, a)
        is_unit = any(gi_reduce_to_rep(gi_mul(a, b), p1_3, reps_p1_3) == idx_one for b in reps_p1_3)
        # Check nilpotency up to power 8
        cur = (1, 0)
        is_nilp = False
        for m in range(1, 9):
            cur = gi_mul(cur, a)
            if gi_reduce_to_rep(cur, p1_3, reps_p1_3) == idx_zero:
                is_nilp = True
                break
        assert is_unit == (not in_p)
        assert is_nilp == in_p
        if is_nilp:
            a3 = gi_mul(gi_mul(a, a), a)
            assert gi_reduce_to_rep(a3, p1_3, reps_p1_3) == idx_zero
    print(f"  Part (b) for Z[i]/((1+i)^3) (size {len(reps_p1_3)}): OK")

    # Parts (c) and (d): I = ((1+i)^2 * (2+i)), norm = 4 * 5 = 20; d = (1+i)(2+i), norm = 10
    p1_2 = gi_mul(p1, p1)
    gen_I = gi_mul(p1_2, p2)
    gen_d = gi_mul(p1, p2)
    reps_I = gi_quotient_ring_elements(gen_I)
    reps_d = gi_quotient_ring_elements(gen_d)
    reps_p1_2 = gi_quotient_ring_elements(p1_2)
    reps_p2 = gi_quotient_ring_elements(p2)

    # CRT bijection check
    crt_pairs = {
        (gi_reduce_to_rep(z, p1_2, reps_p1_2), gi_reduce_to_rep(z, p2, reps_p2))
        for z in reps_I
    }
    assert len(crt_pairs) == len(reps_I) == 20

    one_I = gi_reduce_to_rep((1, 0), gen_I, reps_I)
    one_d = gi_reduce_to_rep((1, 0), gen_d, reps_d)

    units_I = {
        i for i, a in enumerate(reps_I)
        if any(gi_reduce_to_rep(gi_mul(a, b), gen_I, reps_I) == one_I for b in reps_I)
    }
    units_I_pred = {
        i for i, a in enumerate(reps_I)
        if (not gi_divides(p1, a)) and (not gi_divides(p2, a))
    }
    assert units_I == units_I_pred

    units_d = {
        i for i, a in enumerate(reps_d)
        if any(gi_reduce_to_rep(gi_mul(a, b), gen_d, reps_d) == one_d for b in reps_d)
    }
    images = {gi_reduce_to_rep(reps_I[i], gen_d, reps_d) for i in units_I}
    assert images == units_d
    # Expected sizes: |(Z[i]/((1+i)^2))*| = 2*(2-1) = 2; |(Z[i]/(2+i))*| = 5-1 = 4 => 8 and 4
    assert len(units_I) == 8 and len(units_d) == 4
    print(
        f"  Parts (c),(d) for I=((1+i)^2(2+i)) (size {len(reps_I)}), d=(1+i)(2+i) (size {len(reps_d)}): "
        f"|(R/I)*|={len(units_I)}, |(R/(d))*|={len(units_d)} -- OK"
    )


# ============================================================================
# 4. Non-PID sanity check: R = Z[x], p = x, e = 2
# ============================================================================

def check_non_PID_counterexample():
    print("=== 4. Non-PID necessity check: R = Z[x], p = x, e = 2 ===")
    # In Z[x]/(x^2), elements are a0 + a1*x with a0, a1 in Z.
    # (a0 + a1*x)(b0 + b1*x) = a0*b0 + (a0*b1 + a1*b0)*x.
    # For a = 2 + 0*x, phi(a) = 2 != 0 in Z[x]/(x) = Z,
    # yet 2*b0 = 1 has no solution b0 in Z, so a is NOT a unit in Z[x]/(x^2).
    a0 = 2
    assert a0 != 0
    assert not any(a0 * b0 == 1 for b0 in range(-100, 101))
    print("  Confirmed: in Z[x]/(x^2), a=2+(x^2) has phi(a)=2 != 0 but is not a unit (Z[x] is not a PID).")


if __name__ == "__main__":
    check_Z_part_b()
    check_Z_parts_cd()
    check_F2x()
    check_Zi()
    check_non_PID_counterexample()
    print("\nALL CHECKS PASSED.")
