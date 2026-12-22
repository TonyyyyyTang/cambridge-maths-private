"""Check the recurrence against monic orthogonal polynomials built by Gram-Schmidt."""
import sympy as sp
x = sp.symbols('x')

def run(w, N):
    ip = lambda p, q: sp.integrate(sp.expand(w*p*q), (x, -1, 1))
    P = []
    for n in range(N+1):      # Gram-Schmidt on monomials, independent of the recurrence
        P.append(sp.expand(x**n - sum(ip(x**n, q)/ip(q, q)*q for q in P)))
    al, be = [], []
    for n in range(N):
        a = sp.simplify(ip(x*P[n], P[n])/ip(P[n], P[n]))
        b = sp.simplify(ip(P[n], P[n])/ip(P[n-1], P[n-1])) if n else 0
        if n:
            assert sp.simplify(b - ip(x*P[n], P[n-1])/ip(P[n-1], P[n-1])) == 0
            assert b > 0
        rhs = (x-a)*P[n] - (b*P[n-1] if n else 0)
        assert sp.Poly(P[n+1], x).LC() == 1
        assert all(sp.simplify(c) == 0 for c in sp.Poly(sp.expand(P[n+1]-rhs), x).all_coeffs())
        al.append(a); be.append(b)
    return al, be

al, be = run(sp.Integer(1), 6)
assert al == [0]*6 and be[1:] == [sp.Rational(n*n, 4*n*n-1) for n in range(1, 6)]
al, be = run(1+x/2, 5)        # positive and not even: alpha_n must be non-zero
assert al[0] == sp.Rational(1, 6) and any(a != 0 for a in al[1:])
run((1-x)**2 + x**4, 4)
print("PASS IB/2016/P1/q6D: recurrence and both forms of beta_n hold for three weights")
