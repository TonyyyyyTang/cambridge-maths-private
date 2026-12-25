#!/usr/bin/env python3
"""
Computational verification for IB/2019/P4/q11G (Groups, Rings and Modules).
Pure Python 3.13 (no third-party dependencies).

Verifies:
1. Factorization and irreducibility over Q of m(X) = X^7 - 4X^3 = X^3 (X^2 - 2) (X^2 + 2).
2. Strict literal answer for GL_10(Q): 0 (every matrix with minimal polynomial X^7 - 4X^3 is singular).
3. Intended M_10(Q) problem (similarity classes under GL_10(Q)):
   - Exhaustive enumeration by invariant factors -> 5 classes.
   - Exhaustive enumeration by elementary divisors -> 5 classes, exact bijection.
   - Explicit 10x10 rational canonical form matrices A_1..A_5 built and verified:
     * det(A_j) == 0 (so none lies in GL_10(Q)),
     * A_j^7 - 4 A_j^3 == 0,
     * g(A_j) != 0 for every maximal proper divisor g of X^7 - 4X^3,
     * exact elementary-divisor multiplicities recovered from nullity(p(A_j)^m) match
       the construction and are pairwise distinct across all 5 matrices.
4. Smith Normal Form and abelian-group uniqueness formula sanity check over Z.
"""

from fractions import Fraction
from itertools import product


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic over Q (lists [c_0, c_1, ..., c_d], monic/trimmed)
# ---------------------------------------------------------------------------

def poly_trim(p):
    p = [Fraction(c) for c in p]
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_deg(p):
    p = poly_trim(p)
    return len(p) - 1  # -1 for zero polynomial


def poly_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return poly_trim(res)


def poly_sub(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] -= b[i]
    return poly_trim(res)


def poly_mul(a, b):
    a, b = poly_trim(a), poly_trim(b)
    if not a or not b:
        return []
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            res[i + j] += ca * cb
    return poly_trim(res)


def poly_pow(a, e):
    res = [Fraction(1)]
    base = poly_trim(a)
    for _ in range(e):
        res = poly_mul(res, base)
    return res


def poly_divmod(a, b):
    a = poly_trim(a)
    b = poly_trim(b)
    assert b, "Division by zero polynomial"
    db = len(b) - 1
    lc = b[-1]
    rem = list(a)
    if len(rem) < len(b):
        return [], rem
    q = [Fraction(0)] * (len(rem) - len(b) + 1)
    for i in range(len(rem) - 1, db - 1, -1):
        if len(rem) - 1 >= i and rem[i] != 0:
            coeff = rem[i] / lc
            q[i - db] = coeff
            for j in range(db + 1):
                rem[i - db + j] -= coeff * b[j]
    return poly_trim(q), poly_trim(rem)


def poly_divides(a, b):
    """Return True iff nonzero polynomial a divides b in Q[X]."""
    _, r = poly_divmod(b, a)
    return len(r) == 0


def poly_eval(p, x):
    x = Fraction(x)
    val = Fraction(0)
    for c in reversed(p):
        val = val * x + c
    return val


def poly_str(p):
    p = poly_trim(p)
    if not p:
        return "0"
    terms = []
    for deg in range(len(p) - 1, -1, -1):
        c = p[deg]
        if c == 0:
            continue
        sign = "-" if c < 0 else "+"
        ac = abs(c)
        if deg == 0:
            body = f"{ac}"
        elif deg == 1:
            body = "X" if ac == 1 else f"{ac}X"
        else:
            body = f"X^{deg}" if ac == 1 else f"{ac}X^{deg}"
        if not terms:
            terms.append(f"-{body}" if c < 0 else body)
        else:
            terms.append(f" {sign} {body}")
    return "".join(terms)


# ---------------------------------------------------------------------------
# Exact matrix arithmetic over Q
# ---------------------------------------------------------------------------

def mat_zero(n):
    return [[Fraction(0) for _ in range(n)] for _ in range(n)]


def mat_id(n):
    M = mat_zero(n)
    for i in range(n):
        M[i][i] = Fraction(1)
    return M


def mat_add(A, B):
    n = len(A)
    return [[A[i][j] + B[i][j] for j in range(n)] for i in range(n)]


def mat_scale(c, A):
    c = Fraction(c)
    return [[c * x for x in row] for row in A]


def mat_mul(A, B):
    n = len(A)
    C = mat_zero(n)
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik == 0:
                continue
            for j in range(n):
                C[i][j] += aik * B[k][j]
    return C


def mat_poly_eval(p, A):
    n = len(A)
    p = poly_trim(p)
    res = mat_zero(n)
    for c in reversed(p):
        res = mat_mul(res, A)
        if c != 0:
            res = mat_add(res, mat_scale(c, mat_id(n)))
    return res


def mat_is_zero(A):
    return all(x == 0 for row in A for x in row)


def companion_matrix(monic_p):
    """Companion matrix of monic polynomial c_0 + c_1 X + ... + c_{d-1} X^{d-1} + X^d."""
    p = poly_trim(monic_p)
    assert p[-1] == 1
    d = len(p) - 1
    assert d >= 1
    C = mat_zero(d)
    for i in range(1, d):
        C[i][i - 1] = Fraction(1)
    for i in range(d):
        C[i][d - 1] = -p[i]
    return C


def block_diag(blocks):
    n = sum(len(B) for B in blocks)
    M = mat_zero(n)
    off = 0
    for B in blocks:
        k = len(B)
        for i in range(k):
            for j in range(k):
                M[off + i][off + j] = B[i][j]
        off += k
    return M


def mat_rank_and_det(A):
    """Exact Gaussian elimination over Q; returns (rank, det) for square A."""
    n = len(A)
    M = [list(row) for row in A]
    rank = 0
    det = Fraction(1)
    swaps = 0
    for col in range(n):
        pivot = None
        for r in range(rank, n):
            if M[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            det = Fraction(0)
            continue
        if pivot != rank:
            M[rank], M[pivot] = M[pivot], M[rank]
            swaps += 1
        piv_val = M[rank][col]
        det *= piv_val
        for r in range(rank + 1, n):
            if M[r][col] != 0:
                factor = M[r][col] / piv_val
                for c in range(col, n):
                    M[r][c] -= factor * M[rank][c]
        rank += 1
    if rank < n:
        det = Fraction(0)
    elif swaps % 2 == 1:
        det = -det
    return rank, det


def mat_nullity(A):
    r, _ = mat_rank_and_det(A)
    return len(A) - r


# ---------------------------------------------------------------------------
# 1. Verify factorization and irreducibility of X^7 - 4X^3 over Q
# ---------------------------------------------------------------------------

p_X = [Fraction(0), Fraction(1)]              # X
p_m2 = [Fraction(-2), Fraction(0), Fraction(1)]  # X^2 - 2
p_p2 = [Fraction(2), Fraction(0), Fraction(1)]   # X^2 + 2
m_poly = [Fraction(0), Fraction(0), Fraction(0), Fraction(-4),
          Fraction(0), Fraction(0), Fraction(0), Fraction(1)]  # X^7 - 4X^3

prod_poly = poly_mul(poly_mul(poly_pow(p_X, 3), p_m2), p_p2)
assert prod_poly == m_poly, f"Factorization mismatch: {prod_poly} vs {m_poly}"

# Rational Root Theorem check for monic quadratics X^2 - 2 and X^2 + 2:
# any rational root must be an integer dividing +-2, i.e., in {-2, -1, 1, 2}.
for r in (-2, -1, 1, 2):
    assert poly_eval(p_m2, r) != 0
    assert poly_eval(p_p2, r) != 0

print("1. Factorization verified over Q[X]:")
print(f"   m(X) = {poly_str(m_poly)} = ({poly_str(p_X)})^3 ({poly_str(p_m2)}) ({poly_str(p_p2)})")
print("   X^2 - 2 and X^2 + 2 have no rational roots (hence irreducible over Q).")

# ---------------------------------------------------------------------------
# 2. Method 1: Exhaustive invariant-factor enumeration for M_10(Q)
# ---------------------------------------------------------------------------

# All monic non-constant divisors of m(X) = X^3 (X^2 - 2) (X^2 + 2)
divisors = []
for a, b, c in product(range(4), range(2), range(2)):
    if (a, b, c) == (0, 0, 0):
        continue
    poly = poly_mul(poly_mul(poly_pow(p_X, a), poly_pow(p_m2, b)), poly_pow(p_p2, c))
    divisors.append(((a, b, c), poly))


def enum_inv_chains(target_deg, max_exp):
    """Return all chains [e_1, ..., e_t] with e_1 <= ... <= e_t <= max_exp (componentwise),
    each nonzero, and sum of degrees == target_deg."""
    if target_deg == 0:
        return [[]]
    results = []
    for exp, poly in divisors:
        d = poly_deg(poly)
        if d <= target_deg and all(exp[i] <= max_exp[i] for i in range(3)):
            for prefix in enum_inv_chains(target_deg - d, exp):
                results.append(prefix + [exp])
    return results


# Top invariant factor must be d_k = m(X) with exponents (3, 1, 1), degree 7.
# Remaining invariant factors must sum to degree 10 - 7 = 3.
inv_chains = [chain + [(3, 1, 1)] for chain in enum_inv_chains(3, (3, 1, 1))]
inv_chains.sort()

# ---------------------------------------------------------------------------
# 3. Method 2: Exhaustive elementary-divisor enumeration & bijection check
# ---------------------------------------------------------------------------

def partitions_bounded(n, max_part):
    if n == 0:
        return [()]
    res = []
    for first in range(min(n, max_part), 0, -1):
        for rest in partitions_bounded(n - first, first):
            res.append((first,) + rest)
    return res


elem_div_classes = []
# Total degree: (3 + a) + 2*(1 + b) + 2*(1 + c) = 10  <=>  a + 2b + 2c = 3
for b in range(2):
    for c in range(2):
        a = 3 - 2 * b - 2 * c
        if a < 0:
            continue
        for part in partitions_bounded(a, 3):
            exps_X = (3,) + part          # sorted descending
            exps_m2 = (1,) * (1 + b)
            exps_p2 = (1,) * (1 + c)
            # Convert elementary divisors -> invariant factors
            k = max(len(exps_X), len(exps_m2), len(exps_p2))
            pX = (0,) * (k - len(exps_X)) + tuple(reversed(exps_X))
            pm2 = (0,) * (k - len(exps_m2)) + tuple(reversed(exps_m2))
            pp2 = (0,) * (k - len(exps_p2)) + tuple(reversed(exps_p2))
            chain = [(pX[i], pm2[i], pp2[i]) for i in range(k)]
            elem_div_classes.append(((exps_X, exps_m2, exps_p2), chain))

inv_from_elem = sorted(chain for _, chain in elem_div_classes)
assert inv_chains == inv_from_elem, "Invariant factor vs elementary divisor mismatch!"
assert len(inv_chains) == 5, f"Expected 5 classes, got {len(inv_chains)}"

print(f"\n2. Exhaustive enumeration for M_10(Q) with m_A(X) = X^7 - 4X^3:")
print(f"   Invariant-factor method count  : {len(inv_chains)}")
print(f"   Elementary-divisor method count: {len(elem_div_classes)}")
print("   Exact bijection verified: 5 similarity classes in M_10(Q).")

# ---------------------------------------------------------------------------
# 4. Build explicit 10x10 matrices A_1..A_5 and verify every property
# ---------------------------------------------------------------------------

maximal_proper_divisors = [
    ("X^2(X^2-2)(X^2+2)", poly_mul(poly_mul(poly_pow(p_X, 2), p_m2), p_p2)),
    ("X^3(X^2+2)",        poly_mul(poly_pow(p_X, 3), p_p2)),
    ("X^3(X^2-2)",        poly_mul(poly_pow(p_X, 3), p_m2)),
]

def exp_to_poly(e):
    return poly_mul(poly_mul(poly_pow(p_X, e[0]), poly_pow(p_m2, e[1])), poly_pow(p_p2, e[2]))

def recover_elem_div_mults(A, irred_p, max_pow):
    """Recover multiplicities (n_1, ..., n_max_pow) of (irred_p)^m from nullities of p(A)^m."""
    d = poly_deg(irred_p)
    pA = mat_poly_eval(irred_p, A)
    nulls = [0]
    cur = mat_id(len(A))
    for _ in range(1, max_pow + 2):
        cur = mat_mul(cur, pA)
        nulls.append(mat_nullity(cur))
    deltas = []
    for m in range(1, max_pow + 2):
        diff = nulls[m] - nulls[m - 1]
        assert diff % d == 0
        deltas.append(diff // d)
    # n_m = delta_m - delta_{m+1}
    mults = tuple(deltas[m - 1] - deltas[m] for m in range(1, max_pow + 1))
    assert deltas[max_pow] == 0, f"Unexpected higher power of {poly_str(irred_p)}"
    return mults

print("\n3. Explicit 10x10 Rational Canonical Form matrices verified:")
signatures = set()
for idx, chain in enumerate(inv_chains, 1):
    polys = [exp_to_poly(e) for e in chain]
    assert sum(poly_deg(p) for p in polys) == 10
    for i in range(len(polys) - 1):
        assert poly_divides(polys[i], polys[i + 1])
    assert polys[-1] == m_poly

    A = block_diag([companion_matrix(p) for p in polys])
    assert len(A) == 10

    # Check singularity (not in GL_10(Q)!)
    rank, det = mat_rank_and_det(A)
    assert det == 0, f"Matrix {idx} unexpectedly invertible!"

    # Check m(A) == 0
    assert mat_is_zero(mat_poly_eval(m_poly, A)), f"m(A_{idx}) != 0"

    # Check no maximal proper divisor annihilates A
    for name, g in maximal_proper_divisors:
        assert not mat_is_zero(mat_poly_eval(g, A)), f"Proper divisor {name} annihilated A_{idx}!"

    # Recover elementary divisor multiplicities directly from nullities
    mX = recover_elem_div_mults(A, p_X, 3)
    mm2 = recover_elem_div_mults(A, p_m2, 2)
    mp2 = recover_elem_div_mults(A, p_p2, 2)
    sig = (mX, mm2, mp2)
    assert sig not in signatures, f"Duplicate similarity class detected for matrix {idx}!"
    signatures.add(sig)

    # Verify recovered multiplicities match chain exponents
    exp_X_expected = tuple(sum(1 for e in chain if e[0] == k) for k in (1, 2, 3))
    exp_m2_expected = tuple(sum(1 for e in chain if e[1] == k) for k in (1, 2))
    exp_p2_expected = tuple(sum(1 for e in chain if e[2] == k) for k in (1, 2))
    assert sig == (exp_X_expected, exp_m2_expected, exp_p2_expected)

    inv_desc = ", ".join(poly_str(p) for p in polys)
    print(f"   Class {idx}: inv factors = [{inv_desc}]")
    print(f"            det = {det}, rank = {rank}, m(A)=0, min-poly verified, elem-div mults = (X:{mX}, X^2-2:{mm2}, X^2+2:{mp2})")

assert len(signatures) == 5
print("   All 5 matrices are singular (0 in GL_10(Q)), have exact minimal polynomial X^7 - 4X^3,")
print("   and have pairwise distinct similarity invariants (5 distinct classes in M_10(Q)).")

# ---------------------------------------------------------------------------
# 5. Sanity check for parts (a)-(b): SNF over Z & abelian p-group uniqueness
# ---------------------------------------------------------------------------

def mat_mul_int(A, B):
    m, k, n = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]

# Example relation matrix M (3x3) for Z^3 / Im(M)
M = [
    [2, 4, 4],
    [-6, 6, 12],
    [10, -4, -16],
]
# Compute SNF explicitly by elementary operations:
P = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
Q = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
D = [row[:] for row in M]
# Row ops: R2 += 3 R1, R3 -= 5 R1
def add_row(A, P, i, j, c):
    for col in range(len(A[0])):
        A[i][col] += c * A[j][col]
    for col in range(len(P[0])):
        P[i][col] += c * P[j][col]

def add_col(A, Q, i, j, c):
    for row in range(len(A)):
        A[row][i] += c * A[row][j]
    for row in range(len(Q)):
        Q[row][i] += c * Q[row][j]

add_row(D, P, 1, 0, 3)
add_row(D, P, 2, 0, -5)
add_col(D, Q, 1, 0, -2)
add_col(D, Q, 2, 0, -2)
# Now lower-right 2x2 is [[18, 24], [-24, -36]]
# R3 += R2 -> [[18, 24], [-6, -12]], swap R2, R3 and negate -> [[6, 12], [18, 24]]
add_row(D, P, 2, 1, 1)
D[1], D[2] = [-x for x in D[2]], D[1]
P[1], P[2] = [-x for x in P[2]], P[1]
add_row(D, P, 2, 1, -3)
add_col(D, Q, 2, 1, -2)
D[2] = [-x for x in D[2]]
P[2] = [-x for x in P[2]]

assert mat_mul_int(mat_mul_int(P, M), Q) == D
_, detP = mat_rank_and_det([[Fraction(x) for x in r] for r in P])
_, detQ = mat_rank_and_det([[Fraction(x) for x in r] for r in Q])
assert abs(detP) == 1 and abs(detQ) == 1
assert D == [[2, 0, 0], [0, 6, 0], [0, 0, 12]]
assert D[1][1] % D[0][0] == 0 and D[2][2] % D[1][1] == 0

# Verify abelian p-group uniqueness formula n_m = e_{m-1} - 2 e_m + e_{m+1}
# For G = Z/2Z + Z/6Z + Z/12Z, 2-primary part is Z/2Z + Z/2Z + Z/4Z (n_1=2, n_2=1, n_3=0)
p = 2
cyclic_exps = [1, 1, 2]
# Compute |p^m G| by brute force enumeration of elements of G
elements = list(product(*(range(p ** k) for k in cyclic_exps)))
e = []
for m in range(5):
    img = {tuple(((p ** m) * x) % (p ** k) for x, k in zip(el, cyclic_exps)) for el in elements}
    sz = len(img)
    exp_val = 0
    while p ** exp_val < sz:
        exp_val += 1
    assert p ** exp_val == sz
    e.append(exp_val)

recovered_n = [e[m - 1] - 2 * e[m] + e[m + 1] for m in range(1, 4)]
assert recovered_n == [2, 1, 0], f"Unexpected recovered multiplicities: {recovered_n}"

print("\n4. Parts (a)-(b) sanity checks passed:")
print(f"   SNF of sample integer matrix M: diag(2, 6, 12) with |det P|={abs(detP)}, |det Q|={abs(detQ)}")
print(f"   Uniqueness formula on 2-primary part (Z/2 + Z/2 + Z/4): e = {e}, recovered n_1..n_3 = {recovered_n}")
print("\nALL CHECKS PASSED.")
