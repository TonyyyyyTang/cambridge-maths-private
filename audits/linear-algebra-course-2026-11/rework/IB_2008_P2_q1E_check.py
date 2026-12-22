# Supplementary sanity checks; the question is a proof question.
import itertools
import sympy as sp
vals = (-1, 0, 1)
count = 0
for t in itertools.product(vals, repeat=4):
    A = sp.Matrix(2, 2, t)
    r = A.rank()
    null = len(A.nullspace())
    assert r + null == 2                       # rank-nullity
    assert (r == 2) == (null == 0)             # surjective iff injective
    if r == 2:
        # right inverse found by solving A*B = I column by column
        s = sp.symbols('s0:4')
        B = sp.Matrix(2, 2, s)
        sol = sp.solve(list(A*B - sp.eye(2)), s, dict=True)
        assert len(sol) == 1
        B = B.subs(sol[0])
        assert A*B == sp.eye(2) and B*A == sp.eye(2)
        count += 1
assert count > 0
# Squareness is needed: 1x2 times 2x1 gives I_1, but the reverse product is not I_2
P, Q = sp.Matrix([[1, 0]]), sp.Matrix([[1], [0]])
assert P*Q == sp.eye(1) and Q*P != sp.eye(2)
print(f"PASS rank-nullity on 81 matrices, right inverse is left inverse for {count} invertible ones")
