import sympy as sp
x = sp.symbols('x')
f = sp.Function('f')(x)
A = lambda g: sp.diff(g, x)
B = lambda g: x*g
assert sp.simplify(A(B(f)) - B(A(f)) - f) == 0

# Second model of the relation, with nonconstant y:
# A g = g' + 2x g, B g = x g; y = exp(-x^2) satisfies A y = 0.
A2 = lambda g: sp.diff(g, x) + 2*x*g
assert sp.simplify(A2(B(f)) - B(A2(f)) - f) == 0
for op, y in [(A, sp.Integer(1)), (A2, sp.exp(-x**2))]:
    assert sp.simplify(op(y)) == 0
    v = [y]
    for i in range(1, 9):
        v.append(B(v[-1]))
    for i in range(9):
        rhs = i*v[i-1] if i else 0
        assert sp.simplify(op(v[i]) - rhs) == 0
        # A^i B^i y = i! y, and A^(i+1) B^i y = 0
        w = v[i]
        for _ in range(i):
            w = sp.expand(op(w))
        assert sp.simplify(w - sp.factorial(i)*y) == 0
        assert sp.simplify(op(w)) == 0
    # independence: Wronskian of y, By, ..., B^4 y is not identically zero
    assert sp.simplify(sp.wronskian(v[:5], x)) != 0

# Formal check in the Weyl algebra: normal ordering using only AB = BA + 1.
def mulA(p):            # p = {(b,a): c} means sum c B^b A^a ; returns A*p
    out = {}
    for (b, a), c in p.items():
        # A B^b = B^b A + b B^(b-1): derive by moving A past one B at a time
        res = {}
        done, left = 0, b
        # A B^b = B(A B^(b-1)) + B^(b-1), iterated b times
        while left > 0:
            res[(done + left - 1, a)] = res.get((done + left - 1, a), 0) + c
            done += 1; left -= 1
        res[(b, a + 1)] = res.get((b, a + 1), 0) + c
        for k, val in res.items():
            out[k] = out.get(k, 0) + val
    return out
for i in range(10):
    r = mulA({(i, 0): 1})
    ony = {b: c for (b, a), c in r.items() if a == 0}   # apply to y, A y = 0
    assert ony == ({i-1: i} if i else {})
print("PASS: [A,B]=1 and A B^i y = i B^(i-1) y checked for i<=9; A^i B^i y = i! y; independence")
