"""Blind audit check, IB 2018 P2 q17B."""
import sympy as sp
r = sp.symbols('r', positive=True); n, al = sp.symbols('n alpha', positive=True)
def res(R, l, n):
    return sp.diff(R, r, 2)+2/r*sp.diff(R, r)-l*(l+1)/r**2*R+2*(-1/(2*n**2)+1/r)*R
R = r**al*sp.exp(-r/n)
q = sp.expand(sp.simplify(res(R, n-1, n)/R))
want = (al*(al+1)-n*(n-1))/r**2+2*(1-(al+1)/n)/r
assert sp.simplify(q-want) == 0
assert sp.solve([sp.numer(sp.together(1-(al+1)/n))], [al], dict=True) == [{al: n-1}]
assert sp.simplify(want.subs(al, n-1)) == 0
for N in range(1, 8):
    f = r**(N-1)*sp.exp(-r/sp.Integer(N))
    assert sp.simplify(res(f, N-1, sp.Integer(N))) == 0
    I = lambda p: sp.integrate(r**p*f**2, (r, 0, sp.oo))
    assert I(3)/I(2) == sp.Rational(N*(2*N+1), 2)
# degeneracy: count l with a terminating series, by the recurrence
# (j+1)(j+2l+2) a_{j+1} = 2((j+l+1)/n - 1) a_j
for N in range(1, 7):
    deg = 0
    for l in range(0, 12):
        a, c, j = [sp.Integer(1)], 1, 0
        while j < 15 and a[-1] != 0:
            a.append(2*(sp.Rational(j+l+1, N)-1)*a[-1]/((j+1)*(j+2*l+2))); j += 1
        if a[-1] == 0:
            f = r**l*sum(cj*r**i for i, cj in enumerate(a))*sp.exp(-r/sp.Integer(N))
            assert sp.simplify(res(f, l, sp.Integer(N))) == 0
            assert l <= N-1
            deg += 2*l+1
    assert deg == N**2
print("PASS: alpha=n-1; <r>=n(2n+1)/2; degeneracy n^2 (2n^2 with spin)")
