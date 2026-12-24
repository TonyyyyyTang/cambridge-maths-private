"""Blind audit check: stability polynomials of explicit Runge-Kutta methods."""
import sympy as sp
z = sp.symbols('z'); R = sp.Rational
def stab(A, b):
    k = []                                   # h*k_i / y_n
    for i in range(len(b)):
        k.append(sp.expand(z*(1 + sum(A[i][j]*k[j] for j in range(i)))))
    return sp.expand(1 + sum(bi*ki for bi, ki in zip(b, k)))
# generic coefficients, s = 1..5: degree <= s, p(0)=1, top coefficient b_s a_{s,s-1}...a_{21}
for s in range(1, 6):
    A = [[sp.Symbol(f'a{i+1}{j+1}') for j in range(s)] for i in range(s)]
    b = [sp.Symbol(f'b{i+1}') for i in range(s)]
    p = sp.Poly(stab(A, b), z)
    assert p.degree() == s and p.eval(0) == 1
    assert sp.expand(p.LC() - b[-1]*sp.prod([A[i][i-1] for i in range(1, s)])) == 0
print('generic s=1..5: degree s, p(0)=1, leading coeff = b_s*prod a_{i,i-1}')
T = lambda s: sum(z**m/sp.factorial(m) for m in range(s+1))
M = {'Euler': ([[0]], [1]),
     'midpoint': ([[0, 0], [R(1, 2), 0]], [0, 1]),
     'Kutta3': ([[0]*3, [R(1, 2), 0, 0], [-1, 2, 0]], [R(1, 6), R(2, 3), R(1, 6)]),
     'RK4': ([[0]*4, [R(1, 2), 0, 0, 0], [0, R(1, 2), 0, 0], [0, 0, 1, 0]], [R(1, 6), R(1, 3), R(1, 3), R(1, 6)])}
for n, (A, b) in M.items():
    p = stab(A, b); s = len(b); print(n, p)
    assert sp.expand(p - T(s)) == 0
    assert abs(p.subs(z, -10)) > 1           # -10 not in the stability domain
# degree can drop below s; constant case p=1
assert stab([[0, 0], [1, 0]], [1, 0]) == 1 + z
assert stab([[0, 0], [1, 0]], [1, -1]) == 1 - z**2
assert stab([[0]], [0]) == 1
print('degree < s and p==1 examples confirmed')
# implicit 1-stage order-1 method (backward Euler) breaks the last formula
print('backward Euler:', sp.series(1/(1-z), z, 0, 3), ' vs 1+z')
print('ALL OK')
