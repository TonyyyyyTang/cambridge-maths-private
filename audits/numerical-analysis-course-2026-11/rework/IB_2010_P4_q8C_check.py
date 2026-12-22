"""Check the iterated-interpolation recurrence and the numerical cubic."""
import sympy as sp
x = sp.symbols('x')

def iterated(xs, fs):
    """Table T[(m, j)] = I_{0,...,m-1,j}, exactly as defined in the question."""
    n = len(xs) - 1
    T = {(1, j): (fs[0]*(xs[j]-x) - fs[j]*(xs[0]-x))/(xs[j]-xs[0]) for j in range(1, n+1)}
    for k in range(2, n+1):
        for j in range(k, n+1):
            T[k, j] = (T[k-1, k-1]*(xs[j]-x) - T[k-1, j]*(xs[k-1]-x))/(xs[j]-xs[k-1])
    return T

# Generic data: symbolic nodes and values, every table entry.
X = sp.symbols('x0:4'); F = sp.symbols('f0:4')
T = iterated(X, F)
for (m, j), e in T.items():
    num, den = sp.fraction(sp.together(e))
    q, r = sp.div(sp.Poly(num, x), sp.Poly(den, x))
    assert r.is_zero and q.degree() <= m, (m, j)
    for i in list(range(m)) + [j]:
        assert sp.simplify(e.subs(x, X[i]) - F[i]) == 0, (m, j, i)

xs = [sp.Integer(v) for v in (-1, 0, 2, 5)]; fs = [sp.Integer(v) for v in (33, 5, 9, 1335)]
T = iterated(xs, fs)
want = {(1, 1): 5-28*x, (1, 2): 25-8*x, (1, 3): 250+217*x,
        (2, 2): 10*x**2-18*x+5, (2, 3): 49*x**2+21*x+5, (3, 3): 13*x**3-3*x**2-44*x+5}
for key, w in want.items():
    assert sp.expand(T[key]-w) == 0, key
p = want[3, 3]
assert [p.subs(x, a) for a in xs] == fs
assert sp.expand(sp.interpolate(list(zip(xs, fs)), x) - p) == 0
# the degree may be less than k: constant data
assert sp.expand(iterated(xs, [sp.Integer(1)]*4)[3, 3]) == 1
print("PASS IB/2010/P4/q8C: symbolic recurrence to k=3; cubic 13x^3-3x^2-44x+5")
