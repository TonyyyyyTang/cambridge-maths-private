from sympy import symbols, integrate, diff, expand, Matrix, Poly, legendre
t = symbols('t')
ip = lambda f, g: integrate(expand(f*g), (t, -1, 1))
al = lambda f: expand((1-t**2)*diff(f, t, 2) - 2*t*diff(f, t))
N = 7
mon = [t**i for i in range(N+1)]
for f in mon:                       # alpha preserves degree <= n
    assert al(f) == 0 or Poly(al(f), t).degree() <= Poly(f, t).degree()
    assert expand(al(f) - diff((1-t**2)*diff(f, t), t)) == 0
G = Matrix(N+1, N+1, lambda i, j: ip(mon[i], mon[j]))
assert G == G.T and all(G[:k, :k].det() > 0 for k in range(1, N+2))   # positive definite
for f in mon:
    for g in mon:
        lhs = ip(al(f), g)
        assert lhs == ip(f, al(g))
        assert lhs == -integrate(expand((1-t**2)*diff(f, t)*diff(g, t)), (t, -1, 1))
for k in range(N+1):
    assert expand(al(legendre(k, t)) + k*(k+1)*legendre(k, t)) == 0
print("PASS IB/2010/P4/q1F: Gram matrix positive definite, <af,g>=<f,ag>=-int(1-t^2)f'g' on monomials to degree 7")
