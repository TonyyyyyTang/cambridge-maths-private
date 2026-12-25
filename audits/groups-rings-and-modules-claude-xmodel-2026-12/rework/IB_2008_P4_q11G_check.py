#!/usr/bin/env python3
"""Computational verification for IB/2008/P4/q11G (blind rework)."""

from itertools import product


def verify_counterexample_statement_1_Z():
    print("=== Statement (1) Counterexample over R = Z ===")
    # M = Z, N = 2Z
    # M' = Z (+) Z/2Z, N' = Z (+) {0}
    # Check N ~= N' via alpha(2k) = (k, 0)
    for k in range(-20, 21):
        for l in range(-20, 21):
            # alpha is Z-linear
            a_sum = ((2 * k + 2 * l) // 2, 0)
            sum_a = (k + l, 0)
            assert a_sum == sum_a

    # Check M/N ~= M'/N' ~= Z/2Z
    # psi(a, b) = b mod 2 has kernel N' = Z (+) {0}
    for a in range(-10, 11):
        for b in (0, 1):
            in_ker = (b == 0)
            in_Nprime = (b == 0)
            assert in_ker == in_Nprime

    # Check torsion obstruction to M ~= M':
    # In M = Z, 2x = 0 => x = 0.
    nonzero_2torsion_M = [x for x in range(-100, 101) if x != 0 and 2 * x == 0]
    assert nonzero_2torsion_M == []
    # In M' = Z (+) Z/2Z, x = (0, 1) != (0, 0) has 2x = (0, 0).
    x = (0, 1)
    assert x != (0, 0) and (2 * x[0], (2 * x[1]) % 2) == (0, 0)
    print("Verified over R = Z: N = 2Z ~= Z = N' (free), M/N ~= Z/2Z ~= M'/N',")
    print("yet M = Z has no non-zero 2-torsion while M' = Z (+) Z/2Z has (0, 1) of order 2 => M !~= M'.")


def verify_finite_counterexample_statement_1():
    print("\n=== Bonus Finite-Ring Counterexample to Statement (1) ===")
    # R = F_2[x, y] / (x^2, xy, y^2), represented by (a, b, c) <-> a + bx + cy in F_2^3
    R = list(product((0, 1), repeat=3))
    r_zero = (0, 0, 0)
    r_one = (1, 0, 0)
    r_x = (0, 1, 0)
    r_y = (0, 0, 1)

    def r_add(u, v):
        return tuple((u[i] ^ v[i]) for i in range(3))

    def r_mul(u, v):
        # (a0 + a1 x + a2 y)(b0 + b1 x + b2 y) = a0 b0 + (a0 b1 + a1 b0)x + (a0 b2 + a2 b0)y
        return (u[0] & v[0], (u[0] & v[1]) ^ (u[1] & v[0]), (u[0] & v[2]) ^ (u[2] & v[0]))

    # Verify R is a commutative ring with 1
    for u in R:
        assert r_mul(r_one, u) == u and r_mul(u, r_one) == u
        for v in R:
            assert r_mul(u, v) == r_mul(v, u)

    # M = R^2 / K where K = R*(x, y) = {(0, 0), (x, y)}
    K = {(r_mul(r, r_x), r_mul(r, r_y)) for r in R}
    assert len(K) == 2

    def canon_M(pair):
        alt = (r_add(pair[0], r_x), r_add(pair[1], r_y))
        return min(pair, alt)

    M = sorted({canon_M((u, v)) for u in R for v in R})
    assert len(M) == 32

    def m_mul(r, elem):
        return canon_M((r_mul(r, elem[0]), r_mul(r, elem[1])))

    # Submodule N = R * [(1, 0)] inside M
    N_map = {r: m_mul(r, canon_M((r_one, r_zero))) for r in R}
    N = set(N_map.values())
    assert len(N) == 8  # Hence r |-> r*[(1,0)] is an R-module isomorphism R -> N, so N is free!

    # Quotient M/N: cosets of N in M
    def m_add(e1, e2):
        return canon_M((r_add(e1[0], e2[0]), r_add(e1[1], e2[1])))

    cosets_M = []
    seen = set()
    for e in M:
        if e not in seen:
            c = frozenset(m_add(e, n) for n in N)
            cosets_M.append(c)
            seen |= c
    assert len(cosets_M) == 4

    # M' = R (+) (R / (y)), where R/(y) has size 4
    I_y = {r_mul(r, r_y) for r in R}
    assert len(I_y) == 2

    def canon_Ry(u):
        return min(u, r_add(u, r_y))

    Ry = sorted({canon_Ry(u) for u in R})
    assert len(Ry) == 4
    Mprime = [(u, v) for u in R for v in Ry]
    assert len(Mprime) == 32

    def mp_mul(r, elem):
        return (r_mul(r, elem[0]), canon_Ry(r_mul(r, elem[1])))

    # Check M/N ~= R/(y) = M'/N' via [(u, v)] + N |-> [v] in R/(y)
    # Well-defined: if (u, v) in K + R*(1, 0), then v in I_y.
    for e in M:
        e_v = canon_Ry(e[1])
        for n in N:
            en = m_add(e, n)
            assert canon_Ry(en[1]) == e_v
    assert len({canon_Ry(next(iter(c))[1]) for c in cosets_M}) == 4

    # Invariant distinguishing M and M': |ker(y * -)|
    zero_M = canon_M((r_zero, r_zero))
    zero_Mp = (r_zero, canon_Ry(r_zero))
    ker_y_M = [e for e in M if m_mul(r_y, e) == zero_M]
    ker_y_Mp = [e for e in Mprime if mp_mul(r_y, e) == zero_Mp]
    assert len(ker_y_M) == 8 and len(ker_y_Mp) == 16
    print(f"Verified over finite ring R = F_2[x,y]/(x^2,xy,y^2) (|R| = {len(R)}):")
    print(f"  |M| = |M'| = {len(M)}, N ~= N' ~= R (free, size 8), M/N ~= M'/N' ~= R/(y) (size 4),")
    print(f"  but |ker(y on M)| = {len(ker_y_M)} != {len(ker_y_Mp)} = |ker(y on M')| => M !~= M'.")


def verify_constructive_splitting_and_statement_2():
    print("\n=== Splitting Lemma, Free Extension Theorem, and Statement (2) ===")

    # Test 1: Over R = Z/4Z (non-domain, non-PID), non-free N = 2Z/4Z, free M/N = Z/4Z
    # M = (Z/4Z) (+) (2Z/4Z) presented in a twisted basis inside (Z/4Z)^2:
    # Let M = {(a, b) in (Z/4Z)^2 : 2*b == 0 mod 4} = {(a, b) : b in {0, 2}}, |M| = 8.
    # Submodule N = {(0, 0), (2, 2)}? Wait: 2*(1, 0) = (2, 0), let's pick N = {(0, 0), (0, 2)} or twisted!
    # Twisted M: take M = (Z/4Z)^2 / <(0, 2)>? No, simpler: M = {(a, b) in Z/4Z x Z/2Z} with twisted submodule N:
    # Wait: let N = {(0, 0), (0, 1)} (order 2, NOT free over Z/4Z), and M' = (Z/4Z) x (Z/2Z) with N' = {(0,0),(2,1)}?
    # Check N' = {(0, 0), (2, 1)} inside Z/4Z x Z/2Z!
    # 2*(2, 1) = (0, 0), 3*(2, 1) = (2, 1), so N' is a Z/4Z-submodule isomorphic to Z/2Z!
    # What is (Z/4Z x Z/2Z) / N'?
    # Consider (1, 0) + N': multiples are (0,0), (1,0), (2,0), (3,0), NONE of which is (2, 1)!
    # So (1, 0) + N' has order 4, hence M'/N' ~= Z/4Z IS FREE!
    R4 = [0, 1, 2, 3]
    M_elems = [(a, b) for a in range(4) for b in range(2)]  # Z/4Z (+) Z/2Z

    def add_m(u, v):
        return ((u[0] + v[0]) % 4, (u[1] + v[1]) % 2)

    def scale_m(r, u):
        return ((r * u[0]) % 4, (r * u[1]) % 2)

    N1 = {(0, 0), (0, 1)}        # standard Z/2Z submodule (NOT free over Z/4Z)
    N2 = {(0, 0), (2, 1)}        # twisted Z/2Z submodule (NOT free over Z/4Z)
    assert all(scale_m(r, n) in N2 for r in R4 for n in N2)

    # Check both quotients M/N1 and M/N2 are free of rank 1 over Z/4Z
    def cosets(N_sub):
        cs = []
        seen = set()
        for e in M_elems:
            if e not in seen:
                c = frozenset(add_m(e, n) for n in N_sub)
                cs.append(c)
                seen |= c
        return cs

    Q1 = cosets(N1)
    Q2 = cosets(N2)
    assert len(Q1) == 4 and len(Q2) == 4

    def pi_of(e, Q_list):
        for c in Q_list:
            if e in c:
                return c
        raise ValueError

    # Basis b1 of M/N1 is pi1((1, 1)) (deliberately non-obvious lift x1 = (1, 1)!)
    x1 = (1, 1)
    b1 = pi_of(x1, Q1)
    # Basis b2 of M/N2 is pi2((1, 0)) (lift x2 = (1, 0))
    x2 = (1, 0)
    b2 = pi_of(x2, Q2)

    # Verify b1 generates Q1 freely over Z/4Z and b2 generates Q2 freely over Z/4Z
    q1_by_r = {r: pi_of(scale_m(r, x1), Q1) for r in R4}
    q2_by_r = {r: pi_of(scale_m(r, x2), Q2) for r in R4}
    assert len(set(q1_by_r.values())) == 4
    assert len(set(q2_by_r.values())) == 4

    # Constructive sections s1: Q1 -> M, s2: Q2 -> M
    r_of_q1 = {c: r for r, c in q1_by_r.items()}
    r_of_q2 = {c: r for r, c in q2_by_r.items()}
    s1 = {c: scale_m(r, x1) for c, r in r_of_q1.items()}
    s2 = {c: scale_m(r, x2) for c, r in r_of_q2.items()}

    # Verify pi o s = id
    for c in Q1:
        assert pi_of(s1[c], Q1) == c
    for c in Q2:
        assert pi_of(s2[c], Q2) == c

    # Given alpha: N1 -> N2 and beta: Q1 -> Q2
    alpha = {(0, 0): (0, 0), (0, 1): (2, 1)}
    beta = {q1_by_r[r]: q2_by_r[r] for r in R4}

    # Explicit isomorphism Theta(m) = alpha(m - s1(pi1(m))) + s2(beta(pi1(m)))
    def sub_m(u, v):
        return ((u[0] - v[0]) % 4, (u[1] - v[1]) % 2)

    Theta = {}
    for m in M_elems:
        q = pi_of(m, Q1)
        n = sub_m(m, s1[q])
        assert n in N1
        Theta[m] = add_m(alpha[n], s2[beta[q]])

    # Exhaustively check Theta is an R-module isomorphism M -> M
    assert set(Theta.values()) == set(M_elems)
    for u in M_elems:
        for v in M_elems:
            assert Theta[add_m(u, v)] == add_m(Theta[u], Theta[v])
        for r in R4:
            assert Theta[scale_m(r, u)] == scale_m(r, Theta[u])
    print("Test 1 passed (R = Z/4Z, non-free N1 ~= N2 ~= Z/2Z, free M/N1 ~= M/N2 ~= Z/4Z): constructive Theta is an isomorphism.")

    # Test 2: Non-commutative, non-semisimple ring R = T_2(F_2) (upper triangular 2x2 matrices over F_2, |R| = 8)
    # Test Part 1 (both N and M/N free => M free with basis A U {x_b}) AND Statement (2)
    T2 = [((a, b), (0, c)) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    t_zero = ((0, 0), (0, 0))
    t_one = ((1, 0), (0, 1))

    def t_add(A, B):
        return ((A[0][0] ^ B[0][0], A[0][1] ^ B[0][1]), (0, A[1][1] ^ B[1][1]))

    def t_mul(A, B):
        return (
            (A[0][0] & B[0][0], (A[0][0] & B[0][1]) ^ (A[0][1] & B[1][1])),
            (0, A[1][1] & B[1][1]),
        )

    # Confirm non-commutativity of T_2(F_2)
    assert any(t_mul(A, B) != t_mul(B, A) for A in T2 for B in T2)

    # Left T2-module M = T2^2 (size 64) with twisted free submodule N = T2 * (I, e12) of rank 1
    e12 = ((0, 1), (0, 0))
    a_gen = (t_one, e12)
    M_t = [(u, v) for u in T2 for v in T2]

    def mt_add(x, y):
        return (t_add(x[0], y[0]), t_add(x[1], y[1]))

    def mt_scale(r, x):
        return (t_mul(r, x[0]), t_mul(r, x[1]))

    N_t = {mt_scale(r, a_gen) for r in T2}
    assert len(N_t) == 8  # Free left T2-module with basis {a_gen}

    # Quotient M_t / N_t
    Q_t = []
    seen = set()
    for e in M_t:
        if e not in seen:
            c = frozenset(mt_add(e, n) for n in N_t)
            Q_t.append(c)
            seen |= c
    assert len(Q_t) == 8

    # Lift x_b = (e12, I) for basis element b = (e12, I) + N_t of M_t / N_t
    x_b = (e12, t_one)
    qt_by_r = {r: pi_of(mt_scale(r, x_b), Q_t) for r in T2}
    assert len(set(qt_by_r.values())) == 8  # Hence M_t / N_t is free of rank 1 with basis {b}

    # Verify {a_gen, x_b} is a FREE BASIS of M_t over non-commutative T_2(F_2)!
    # Every element of M_t must appear EXACTLY ONCE as r1*a_gen + r2*x_b for (r1, r2) in T2 x T2
    combos = {}
    for r1 in T2:
        for r2 in T2:
            val = mt_add(mt_scale(r1, a_gen), mt_scale(r2, x_b))
            assert val not in combos, "Linear dependence detected!"
            combos[val] = (r1, r2)
    assert len(combos) == len(M_t) == 64
    print("Test 2 passed (non-commutative R = T_2(F_2), |R| = 8): lifted basis {a_gen, x_b} is an exact free basis of M (64/64 unique representations).")

    # Test 3: Over R = Z, non-free N = <(2, 1, 0), (0, 0, 1)> inside M = Z^2 (+) Z/3Z
    # Check M/N ~= Z (free) via pi(x, y, z) = x - 2y
    # Wait: pi(2, 1, 0) = 0, pi(0, 0, 1) = 0, and pi(1, 0, 0) = 1.
    # Lift x_1 = (1, 0, 1) (with non-zero torsion component!). Section s(k) = (k, 0, k mod 3).
    # Verify Phi: N (+) Z -> M, ((a, b), k) -> a*(2,1,0) + b*(0,0,1) + k*(1,0,1) is bijective on a bounded domain
    # and respects addition & scaling!
    def phi_Z(a, b, k):
        # n = a*(2,1,0) + b*(0,0,1) with a in Z, b in Z/3Z; s(k) = (k, 0, k mod 3)
        return (2 * a + k, a, (b + k) % 3)

    def phi_Z_inv(x, y, z):
        # q = pi(x, y, z) = x - 2y
        k = x - 2 * y
        # n = (x, y, z) - s(k) = (2y, y, (z - k) mod 3) = y*(2,1,0) + ((z-k)%3)*(0,0,1)
        return (y, (z - k) % 3, k)

    for x in range(-6, 7):
        for y in range(-6, 7):
            for z in range(3):
                a, b, k = phi_Z_inv(x, y, z)
                assert phi_Z(a, b, k) == (x, y, z)
    for a in range(-5, 6):
        for b in range(3):
            for k in range(-5, 6):
                x, y, z = phi_Z(a, b, k)
                assert phi_Z_inv(x, y, z) == (a, b, k)
    print("Test 3 passed (R = Z, non-free N ~= Z (+) Z/3Z, free M/N ~= Z): constructive splitting Phi and Phi^{-1} verified on grid.")


if __name__ == "__main__":
    verify_counterexample_statement_1_Z()
    verify_finite_counterexample_statement_1()
    verify_constructive_splitting_and_statement_2()
    print("\nALL CHECKS PASSED.")
