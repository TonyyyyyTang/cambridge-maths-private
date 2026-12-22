"""Blind audit check: IB 2018 P2 q19D (orthogonal polynomials)."""
from sympy import symbols, integrate, Rational as F, expand, Poly, diff, exp, oo

x = symbols('x', real=True)
leg = lambda p, q: integrate(expand(p*q), (x, -1, 1))
lag = lambda p, q: integrate(expand(p*q)*exp(-x), (x, 0, oo))


def gs(ip, N, qf=None):
    P = [x**0]
    for n in range(N):
        q = expand(qf(n+1) if qf else x*P[n])
        P.append(expand(q-sum(ip(q, p)/ip(p, p)*p for p in P)))
    return P


def three(ip, N):
    P = [x**0]; al = []; be = []
    for n in range(N):
        al.append(ip(P[n], x*P[n])/ip(P[n], P[n]))
        be.append(ip(P[n], P[n])/ip(P[n-1], P[n-1]) if n else 0)
        P.append(expand((x-al[n])*P[n]-(be[n]*P[n-1] if n else 0)))
    return P, al, be


P, al, be = three(leg, 5)
assert P[:4] == [1, x, x**2-F(1, 3), x**3-F(3, 5)*x]
assert al == [0]*5 and be[1:4] == [F(1, 3), F(4, 15), F(9, 35)]
assert [leg(p, p) for p in P[:3]] == [2, F(2, 3), F(8, 45)]
for ip, N in ((leg, 5), (lag, 4)):
    A = three(ip, N)[0]; B = gs(ip, N); C = gs(ip, N, lambda n: x**n+2*x**(n-1)-1)
    assert all(expand(a-b) == 0 and expand(a-c) == 0 for a, b, c in zip(A, B, C))
    for i, p in enumerate(A):
        assert Poly(p, x).degree() == i and Poly(p, x).LC() == 1
        assert all(ip(p, q) == 0 for q in A[:i])

# <xp,q> = <p,xq> is really needed: Sobolev inner product gives a p_0 term in p_4
sob = lambda p, q: leg(p, q)+leg(diff(p, x), diff(q, x))
S = gs(sob, 3)
assert S[3] == x**3-F(9, 10)*x
assert sob(x*S[3], S[0]) == -F(1, 5)
print("PASS: IB 2018 P2 q19D Gram-Schmidt, three-term recurrence and Legendre polynomials verified")
