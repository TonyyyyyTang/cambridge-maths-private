import random
import sympy as sp

def inertia(S):
    """(positive, negative, zero) counts by exact symmetric elimination over Q."""
    S = sp.Matrix(S); d = []
    while S.rows:
        n = S.rows
        i = next((i for i in range(n) if S[i, i] != 0), None)
        if i is None:
            pr = next(((i, j) for i in range(n) for j in range(i) if S[i, j] != 0), None)
            if pr is None:
                d += [0]*n; break
            i, j = pr
            E = sp.eye(n); E[j, i] = 1         # v_i -> v_i + v_j
            S = E.T*S*E
        a = S[i, i]; d.append(a)
        rest = [k for k in range(n) if k != i]
        S = sp.Matrix(len(rest), len(rest), lambda r, c: S[rest[r], rest[c]] - S[rest[r], i]*S[i, rest[c]]/a)
    return (sum(bool(v > 0) for v in d), sum(bool(v < 0) for v in d), sum(bool(v == 0) for v in d))

def sig(S):
    p, m, _ = inertia(S); return p - m

random.seed(1)
def rnd(n, m): return sp.Matrix(n, m, lambda i, j: random.randint(-3, 3))
def rinv(n):
    while True:
        P = rnd(n, n)
        if P.det() != 0: return P

assert inertia(sp.diag(2, -1, 0, 5)) == (2, 1, 1) and inertia([[0, 1], [1, 0]]) == (1, 1, 0)

# Law of inertia + quotient by a subspace R of the radical (R proper in it, and equal to it)
for _ in range(25):
    D = rnd(3, 3); D = D + D.T
    S0 = sp.diag(D, sp.zeros(2))
    P = rinv(5); Pi = P.inv()
    S = Pi.T*S0*Pi                       # columns of P are the old basis; the last two span part of the radical
    assert sig(S) == sig(S0)
    for k in (1, 2):
        Rb = P[:, 5 - k:]
        assert S*Rb == sp.zeros(5, k)
        while True:                      # random complement gives a basis of V/R
            C = rnd(5, 5 - k)
            if C.row_join(Rb).det() != 0: break
        assert sig(C.T*S*C) == sig(S)    # Gram matrix of q' on V/R

# Hyperbolic plane splitting, including degenerate forms and dim V = 2
for t in range(40):
    n = random.choice([2, 3, 4, 5])
    c = random.randint(-3, 3)
    S1 = rnd(n, n); S1 = S1 + S1.T
    if t % 3 == 0 and n > 2:
        S1[n-1, :] = sp.zeros(1, n); S1[:, n-1] = sp.zeros(n, 1)
    S1[0, 0] = 0; S1[0, 1] = S1[1, 0] = 1; S1[1, 1] = c
    P = rinv(n); Pi = P.inv(); S = Pi.T*S1*Pi
    e, f = P[:, 0], P[:, 1]
    assert (e.T*S*e)[0] == 0 and (e.T*S*f)[0] == 1
    W = e.row_join(f)
    assert W.rank() == 2 and (W.T*S*W).det() == -1
    U = (W.T*S).nullspace()
    assert len(U) == n - 2
    if U:
        Um = sp.Matrix.hstack(*U)
        assert W.row_join(Um).rank() == n and W.T*S*Um == sp.zeros(2, n - 2)
        sU, iU = sig(Um.T*S*Um), inertia(Um.T*S*Um)
    else:
        sU, iU = 0, (0, 0, 0)
    assert sU == sig(S)
    p, m, z = inertia(S)
    assert (p - 1, m - 1, z) == iU       # one + and one - removed
    g = f - (f.T*S*f)[0]/sp.Integer(2)*e
    a, b = e + g, e - g
    assert (a.T*S*a)[0] == 2 and (b.T*S*b)[0] == -2 and (a.T*S*b)[0] == 0
print("PASS inertia, quotient signature, hyperbolic-plane splitting (exact rational random tests)")
