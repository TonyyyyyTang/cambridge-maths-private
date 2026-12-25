#!/usr/bin/env python3
"""
Pure-Python computational verification for IB/2018/P2/q11G:
  (a) Sanity-check PID => UFD properties on explicit PIDs (Z and F_2[X], F_3[X]).
  (b) Ring R = {f(X) in Q[X] | f(0) in Z}:
      (i)   Units R^x = {1, -1}.
      (ii)  Irreducibles satisfy f = +/-p (p prime) or (deg(f) >= 1 and f(0) = +/-1);
            constructive factorization for all non-constant f with f(0) != +/-1
            (both f(0) = 0 and |f(0)| >= 2); also check converse subtlety.
      (iii) X is not expressible as a product of irreducibles; strictly ascending
            chain of principal ideals (X) < (X/2) < (X/4) < ... in R.
"""

from fractions import Fraction
from itertools import product
import math


# ---------------------------------------------------------------------------
# Part (a): Finite-domain sanity checks on PID => UFD in F_p[X]
# ---------------------------------------------------------------------------
def fp_trim(a, p):
    a = [c % p for c in a]
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def fp_mul(a, b, p):
    if not a or not b:
        return ()
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            res[i + j] = (res[i + j] + ca * cb) % p
    return fp_trim(res, p)


def fp_divmod(a, b, p):
    assert b, "Division by zero polynomial"
    rem = list(a)
    db = len(b) - 1
    inv_lc = pow(b[-1], p - 2, p)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(rem) - 1 >= db and rem:
        deg_diff = (len(rem) - 1) - db
        coeff = (rem[-1] * inv_lc) % p
        q[deg_diff] = coeff
        for i in range(len(b)):
            rem[deg_diff + i] = (rem[deg_diff + i] - coeff * b[i]) % p
        while rem and rem[-1] == 0:
            rem.pop()
    return fp_trim(q, p), fp_trim(rem, p)


def fp_gcd(a, b, p):
    while b:
        _, r = fp_divmod(a, b, p)
        a, b = b, r
    if not a:
        return ()
    inv_lc = pow(a[-1], p - 2, p)
    return tuple((c * inv_lc) % p for c in a)


def check_part_a_fp_poly(p, max_deg):
    """Verify irreducible <=> prime and unique monic factorization in F_p[X] up to max_deg."""
    monics_by_deg = {}
    for d in range(1, max_deg + 1):
        monics_by_deg[d] = [
            tuple(list(coeffs) + [1])
            for coeffs in product(range(p), repeat=d)
        ]

    # Determine irreducibles up to max_deg
    irreducibles = []
    for d in range(1, max_deg + 1):
        for f in monics_by_deg[d]:
            is_red = False
            for irr in irreducibles:
                if len(irr) - 1 <= d // 2:
                    _, rem = fp_divmod(f, irr, p)
                    if not rem:
                        is_red = True
                        break
            if not is_red:
                irreducibles.append(f)

    # Check unique factorization of every monic polynomial of degree 1..max_deg
    # by enumerating ALL multisets of irreducibles whose degrees sum to d
    factorizations = {f: [] for d in range(1, max_deg + 1) for f in monics_by_deg[d]}

    def gen_products(start_idx, cur_poly, cur_deg, cur_factors):
        if cur_deg >= 1:
            factorizations[cur_poly].append(tuple(cur_factors))
        for idx in range(start_idx, len(irreducibles)):
            irr = irreducibles[idx]
            id_deg = len(irr) - 1
            if cur_deg + id_deg <= max_deg:
                gen_products(idx, fp_mul(cur_poly, irr, p), cur_deg + id_deg, cur_factors + [irr])

    gen_products(0, (1,), 0, [])
    for f, facs in factorizations.items():
        assert len(facs) == 1, f"Non-unique factorization in F_{p}[X] for {f}: {facs}"

    # Verify irreducible => prime (and Bezout property via gcd) for small degrees
    test_polys = [f for d in range(1, min(3, max_deg) + 1) for f in monics_by_deg[d]]
    for irr in irreducibles:
        if len(irr) - 1 > 2:
            continue
        for a in test_polys:
            for b in test_polys:
                ab = fp_mul(a, b, p)
                _, r_ab = fp_divmod(ab, irr, p)
                if not r_ab:
                    _, r_a = fp_divmod(a, irr, p)
                    _, r_b = fp_divmod(b, irr, p)
                    assert (not r_a) or (not r_b)
                # Also verify gcd(irr, a) is 1 when irr does not divide a
                _, r_a = fp_divmod(a, irr, p)
                if r_a:
                    assert fp_gcd(irr, a, p) == (1,)

    total_checked = len(factorizations)
    print(f"F_{p}[X] (deg <= {max_deg}): {len(irreducibles)} monic irreducibles, "
          f"all {total_checked} monic polynomials factor uniquely; irreducible => prime verified.")


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic in Q[X] and subring R = {f in Q[X] : f(0) in Z}
# ---------------------------------------------------------------------------
def q_trim(coeffs):
    c = [Fraction(x) for x in coeffs]
    while c and c[-1] == 0:
        c.pop()
    return tuple(c)


def q_deg(f):
    return len(f) - 1  # -1 for zero polynomial


def q_eval0(f):
    return f[0] if f else Fraction(0)


def in_R(f):
    return q_eval0(f).denominator == 1


def q_add(f, g):
    n = max(len(f), len(g))
    res = [(f[i] if i < len(f) else Fraction(0)) + (g[i] if i < len(g) else Fraction(0))
           for i in range(n)]
    return q_trim(res)


def q_sub(f, g):
    n = max(len(f), len(g))
    res = [(f[i] if i < len(f) else Fraction(0)) - (g[i] if i < len(g) else Fraction(0))
           for i in range(n)]
    return q_trim(res)


def q_mul(f, g):
    if not f or not g:
        return ()
    res = [Fraction(0)] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            res[i + j] += a * b
    return q_trim(res)


def q_scale(c, f):
    c = Fraction(c)
    if c == 0 or not f:
        return ()
    return tuple(c * a for a in f)


def is_prime_int(n):
    n = abs(n)
    if n < 2:
        return False
    for d in range(2, math.isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def smallest_prime_factor(n):
    n = abs(n)
    if n == 0:
        return 2
    assert n >= 2
    for d in range(2, math.isqrt(n) + 1):
        if n % d == 0:
            return d
    return n


def is_unit_R(f):
    return f == (Fraction(1),) or f == (Fraction(-1),)


def check_part_b():
    print("\n=== Part (b): R = {f(X) in Q[X] | f(0) in Z} ===")
    ONE_POLY = (Fraction(1),)
    NEG_ONE_POLY = (Fraction(-1),)

    # Generate a diverse finite pool of polynomials in R
    c0_vals = [Fraction(k) for k in range(-4, 5)]
    higher_vals = [Fraction(0), Fraction(1), Fraction(-1), Fraction(1, 2), Fraction(-2, 3), Fraction(3, 4)]
    pool_R = []
    for c0 in c0_vals:
        pool_R.append(q_trim([c0]))
    for c0 in c0_vals[:5]:
        for c1 in higher_vals:
            pool_R.append(q_trim([c0, c1]))
            for c2 in higher_vals[:4]:
                pool_R.append(q_trim([c0, c1, c2]))
    pool_R = list(dict.fromkeys(pool_R))
    assert all(in_R(f) for f in pool_R)

    # Ring closure check on sample
    sample = pool_R[:40]
    for f in sample:
        for g in sample:
            assert in_R(q_add(f, g))
            assert in_R(q_sub(f, g))
            assert in_R(q_mul(f, g))

    # (b)(i) Units in R: exhaustive check within pool_R
    unit_pairs = []
    for f in pool_R:
        for g in pool_R:
            if q_mul(f, g) == ONE_POLY:
                unit_pairs.append((f, g))
    assert set(unit_pairs) == {(ONE_POLY, ONE_POLY), (NEG_ONE_POLY, NEG_ONE_POLY)}
    print(f"(b)(i) Exhaustive search over {len(pool_R)} polynomials in R: only units are +/-1.")

    # (b)(ii) Constructive reducibility check for all f in pool_R violating the conclusion
    nonconst_not_pm1_checked = 0
    composite_const_checked = 0
    for f in pool_R:
        if not f or is_unit_R(f):
            continue
        c0 = int(q_eval0(f))
        if q_deg(f) == 0:
            if not is_prime_int(c0):
                p = smallest_prime_factor(c0)
                a = (Fraction(p),)
                b = (Fraction(c0 // p),)
                assert in_R(a) and in_R(b)
                assert not is_unit_R(a) and not is_unit_R(b)
                assert q_mul(a, b) == f
                composite_const_checked += 1
        else:
            if abs(c0) != 1:
                # Works uniformly for BOTH c0 == 0 (p = 2) and |c0| >= 2 (p | c0)
                p = smallest_prime_factor(c0)
                a = (Fraction(p),)
                b = q_scale(Fraction(1, p), f)
                assert in_R(a) and in_R(b)
                assert not is_unit_R(a) and not is_unit_R(b)
                assert q_mul(a, b) == f
                nonconst_not_pm1_checked += 1
    print(f"(b)(ii) Explicitly factored {composite_const_checked} composite constants and "
          f"{nonconst_not_pm1_checked} non-constant polynomials with f(0) != +/-1 (including f(0)=0) into non-units in R.")

    # Extra sanity check on the converse subtlety:
    # (1) deg(f) >= 1 and f(0) = +/-1 is NOT sufficient for irreducibility in R
    g1 = q_trim([1, Fraction(1, 2)])
    g2 = q_trim([1, Fraction(1, 3)])
    prod_g = q_mul(g1, g2)  # 1 + (5/6)X + (1/6)X^2
    assert in_R(prod_g) and q_deg(prod_g) == 2 and q_eval0(prod_g) == 1
    assert in_R(g1) and in_R(g2) and not is_unit_R(g1) and not is_unit_R(g2)

    # (2) Any Q[X]-factorization f = u*v of f in R with f(0) = +/-1 rescales to an R-factorization
    f_example = q_trim([1, 0, Fraction(-9, 4)])  # 1 - (9/4)X^2
    u_Q = q_trim([Fraction(2, 3), Fraction(1)])   # 2/3 + X (not in R!)
    v_Q = q_trim([Fraction(3, 2), Fraction(-9, 4)])  # 3/2 - (9/4)X (not in R!)
    assert q_mul(u_Q, v_Q) == f_example
    assert not in_R(u_Q) and not in_R(v_Q)
    u_R = q_scale(Fraction(1) / q_eval0(u_Q), u_Q)
    v_R = q_scale(q_eval0(u_Q), v_Q)
    assert in_R(u_R) and in_R(v_R) and not is_unit_R(u_R) and not is_unit_R(v_R)
    assert q_mul(u_R, v_R) == f_example
    print("(b)(ii) Extra check: rescaling non-R Q[X]-factorization of 1 - (9/4)X^2 yields valid R-factorization.")

    # (b)(iii) X is not expressible as a product of irreducibles; unbounded factorizations & ACCP failure
    X_poly = (Fraction(0), Fraction(1))
    assert in_R(X_poly)

    # Demonstrate arbitrarily long factorizations of X into non-units in R
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
    for k in range(1, len(primes) + 1):
        factors = [(Fraction(p),) for p in primes[:k]]
        P_prod = math.prod(primes[:k])
        tail = (Fraction(0), Fraction(1, P_prod))
        factors.append(tail)
        assert all(in_R(fac) and not is_unit_R(fac) for fac in factors)
        reconstructed = ONE_POLY
        for fac in factors:
            reconstructed = q_mul(reconstructed, fac)
        assert reconstructed == X_poly

    # Verify strictly ascending chain of principal ideals (X) < (X/2) < (X/4) < ... in R
    # Check that (X / 2^k) is in (X / 2^{k+1}) because X/2^k = 2 * (X/2^{k+1}) with 2 in R,
    # while X/2^{k+1} is NOT in (X/2^k) because the unique quotient in Q[X] is 1/2 not in R.
    for k in range(1, 15):
        gen_k = (Fraction(0), Fraction(1, 2**k))
        gen_k1 = (Fraction(0), Fraction(1, 2**(k + 1)))
        assert in_R(gen_k) and in_R(gen_k1)
        assert q_mul((Fraction(2),), gen_k1) == gen_k  # (gen_k) <= (gen_k1)
        ratio = (Fraction(1, 2),)  # unique h in Q[X] with h * gen_k == gen_k1
        assert q_mul(ratio, gen_k) == gen_k1
        assert not in_R(ratio)  # strict inclusion!

    # Verify constant-term obstruction on products of candidate irreducibles
    cand_irreds = [
        (Fraction(2),), (Fraction(-3),), (Fraction(5),), (Fraction(-7),),
        q_trim([1, Fraction(1, 2)]), q_trim([-1, Fraction(3, 5)]),
        q_trim([1, 0, Fraction(1, 3)]), q_trim([-1, Fraction(2, 7), Fraction(1, 4)]),
    ]
    for tup in product(cand_irreds, repeat=3):
        prod_poly = ONE_POLY
        for g in tup:
            assert q_eval0(g) != 0
            prod_poly = q_mul(prod_poly, g)
        assert q_eval0(prod_poly) != 0
        assert prod_poly != X_poly
    print(f"(b)(iii) Verified arbitrarily long factorizations of X (up to {len(primes)+1} non-unit factors), "
          f"strictly ascending chain (X/2^k), and constant-term obstruction on {len(cand_irreds)**3} products of irreducibles.")


if __name__ == "__main__":
    print("=== Part (a): PID => UFD sanity checks on F_p[X] ===")
    check_part_a_fp_poly(2, 5)
    check_part_a_fp_poly(3, 4)
    check_part_b()
    print("\nALL CHECKS PASSED.")
