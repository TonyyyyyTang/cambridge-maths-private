"""Blind audit check, sheet-3 qx07: exact Givens rotations in every order."""
import sympy as sp

A = sp.Matrix([[6, 6, 1], [3, 6, 1], [2, 1, 1]])
R0 = sp.Matrix([[7, 8, sp.Rational(11, 7)], [0, 3, sp.Rational(1, 7)], [0, 0, sp.Rational(5, 7)]])
Q0 = sp.Matrix([[6, -2, -3], [3, 6, 2], [2, -3, 6]]) / 7


def giv(M, p, q, kill, col):
    """Rotate rows p,q so that entry (kill,col) is 0 and the other one is positive."""
    other = p if kill == q else q
    x, y = M[other, col], M[kill, col]
    h = sp.sqrt(sp.nsimplify(sp.simplify(x**2 + y**2)))
    G = sp.eye(3)
    G[other, other] = G[kill, kill] = x / h
    G[other, kill], G[kill, other] = y / h, -y / h
    assert sp.simplify(G.det()) == 1 and sp.simplify(G * G.T - sp.eye(3)) == sp.zeros(3)
    return G, sp.simplify(G * M)


assert A.det() == 15 and sp.simplify(Q0 * R0 - A) == sp.zeros(3) and Q0 * Q0.T == sp.eye(3) and Q0.det() == 1
orders = {
    "(1,2),(1,3),(2,3)": [(0, 1, 1, 0), (0, 2, 2, 0), (1, 2, 2, 1)],
    "(1,3),(1,2),(2,3)": [(0, 2, 2, 0), (0, 1, 1, 0), (1, 2, 2, 1)],
    "(2,3),(1,2),(2,3)": [(1, 2, 2, 0), (0, 1, 1, 0), (1, 2, 2, 1)],
    "(2,3),(1,3),(2,3)": [(1, 2, 1, 0), (0, 2, 2, 0), (1, 2, 2, 1)],
}
for name, seq in orders.items():
    M, P = A, sp.eye(3)
    print("order", name)
    for s in seq:
        G, M = giv(M, *s)
        P = sp.simplify(G * P)
        print("   ", M.tolist())
    assert sp.simplify(M - R0) == sp.zeros(3)
    assert sp.simplify(P.T - Q0) == sp.zeros(3)
    print("    R and Q as claimed")
# The nonsingularity of A is needed: a singular matrix with two admissible factorizations.
Z = sp.Matrix([[0, 1], [0, 0]])
Q2, R2 = sp.Matrix([[0, 1], [-1, 0]]), sp.Matrix([[0, 0], [0, 1]])
assert Q2 * R2 == Z and Q2.det() == 1
print("singular example: [[0,1],[0,0]] = I*[[0,1],[0,0]] = [[0,1],[-1,0]]*[[0,0],[0,1]]")
