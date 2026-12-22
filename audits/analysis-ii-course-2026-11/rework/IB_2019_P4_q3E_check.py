import sympy as sp
x = sp.symbols('x', real=True); n = sp.symbols('n', positive=True)
# (ii) x_n = 1/n lies in [0,1]; f_n(x_n) = 1/e while the pointwise limit there is 0
assert sp.exp(-n*x).subs(x, 1/n) == sp.exp(-1)
assert sp.exp(-n*x).subs(x, 0) == 1
assert sp.limit(sp.exp(-n*sp.Rational(1, 7)), n, sp.oo) == 0
# (iii) f_n = sqrt(x^2+1/n^2) -> |x|, error at most 1/n attained at 0
f = sp.sqrt(x**2 + 1/n**2)
assert sp.simplify(sp.diff(f, x) - x/f) == 0
assert sp.simplify(f.subs(x, 0) - 1/n) == 0
for N in (1, 5, 50):
    for k in range(-20, 21):
        X = sp.Rational(k, 20)
        d = sp.sqrt(X**2 + sp.Rational(1, N**2)) - abs(X)
        assert d > 0 and d <= sp.Rational(1, N)
assert sp.limit(sp.Abs(x)/x, x, 0, '+') == 1 and sp.limit(sp.Abs(x)/x, x, 0, '-') == -1
print("PASS IB/2019/P4/q3E")
