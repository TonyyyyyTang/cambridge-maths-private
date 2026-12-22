"""Determinants of the three families relative to e_1,...,e_n."""
import sympy as sp


def fam(n, kind):
    M = sp.zeros(n)
    for j in range(1, n + 1):
        M[j - 1, j - 1] += 1
        if kind == 'a' and j < n:
            M[j, j - 1] += 1
        if kind == 'b':
            M[j % n, j - 1] += 1
        if kind == 'c':
            M[n - j, j - 1] += (-1)**j
    return M


for n in range(1, 13):
    assert fam(n, 'a').det() == 1
    assert fam(n, 'b').det() == 1 + (-1)**(n + 1)
    c = fam(n, 'c')
    if n % 2 == 0:
        assert c.det() == 2**(n // 2) and c.rank() == n
    else:
        m = (n + 1) // 2
        assert c.det() == 0
        assert c.rank() == (n - 1) // 2 + (1 if m % 2 == 0 else 0)
# spot-check the general term of (c) against the printed vectors, n = 4, 5
assert fam(4, 'c').col(0).T == sp.Matrix([[1, 0, 0, -1]])
assert fam(4, 'c').col(1).T == sp.Matrix([[0, 1, 1, 0]])
assert fam(4, 'c').col(3).T == sp.Matrix([[1, 0, 0, 1]])
assert fam(5, 'c').col(4).T == sp.Matrix([[-1, 0, 0, 0, 1]])
print("PASS IB/linear-algebra/sheet-1/q01: (a) always, (b) iff n odd, (c) iff n even, n=1..12")
