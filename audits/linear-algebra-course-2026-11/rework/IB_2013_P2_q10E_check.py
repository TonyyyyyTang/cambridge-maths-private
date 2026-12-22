"""n+1 vectors in R^n: run the inductive elimination of the proof and check the relation it builds.
Tent functions f_k(x)=max(0,1-2|x-k|): f_k(j)=delta_jk, bounded, hence independent."""
import random
from fractions import Fraction as F
random.seed(2)

def relation(vs, n):
    """vs: n+1 vectors of length n. Returns coefficients, not all zero, with sum c_i v_i = 0."""
    assert len(vs) == n + 1
    if n == 0:
        return [F(1)]
    p = next((i for i, v in enumerate(vs) if v[-1] != 0), None)
    if p is None:                                   # all last coordinates vanish
        return relation([v[:-1] for v in vs[:n]], n - 1) + [F(0)]
    others = [i for i in range(n + 1) if i != p]
    lam = {i: vs[i][-1] / vs[p][-1] for i in others}
    ws = [[a - lam[i] * b for a, b in zip(vs[i], vs[p])] for i in others]
    assert all(w[-1] == 0 for w in ws)
    c = relation([w[:-1] for w in ws], n - 1)
    out = [F(0)] * (n + 1)
    for i, ci in zip(others, c):
        out[i] = ci
        out[p] -= ci * lam[i]
    return out

cnt = 0
for n in range(0, 7):
    for hi in (0, 1, 5):                            # hi=0: all zero vectors, very degenerate
        for _ in range(20):
            vs = [[F(random.randint(-hi, hi)) for _ in range(n)] for _ in range(n + 1)]
            c = relation(vs, n)
            assert any(x != 0 for x in c)
            assert all(sum(c[i] * vs[i][k] for i in range(n + 1)) == 0 for k in range(n))
            cnt += 1

tent = lambda k, x: max(F(0), 1 - 2 * abs(x - k))
for k in range(12):
    for j in range(12):
        assert tent(k, F(j)) == (1 if j == k else 0)
    assert all(0 <= tent(k, F(m, 7)) <= 1 for m in range(-50, 150))
print(f"PASS: nontrivial relation constructed in {cnt} cases (n=0..6, incl. degenerate); tents satisfy f_k(j)=delta_jk")
