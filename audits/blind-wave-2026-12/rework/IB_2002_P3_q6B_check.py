"""Both directions tested for n=0..4 on [a,b]=[0,3]."""
import sympy as sp
x = sp.symbols('x'); a, b = 0, 3
I = lambda f: sp.integrate(sp.expand(f), (x, a, b))
def weights(nodes):               # exact on P_n
    n = len(nodes)-1
    return [I(sp.prod([(x-t)/(s-t) for t in nodes if t != s])) for s in nodes]
import mpmath as mp
mp.mp.dps = 40
for n in range(5):
    c = sp.symbols('c0:%d' % (n+1)); p = x**(n+1)+sum(c[i]*x**i for i in range(n+1))
    s = sp.solve([I(p*x**j) for j in range(n+1)], c); p = p.subs(s)
    z = [sp.Rational(str(r)) for r in sp.Poly(p, x).nroots(n=40)]
    w = weights(z)
    err = [abs(sp.N(sum(wi*zi**m for wi, zi in zip(w, z))-I(x**m), 30)) for m in range(2*n+3)]
    assert max(err[:2*n+2]) < 1e-25 and err[2*n+2] > 1e-6
    # converse: any other nodes (exact on P_n) fail somewhere in P_{2n+1}
    y = [sp.Rational(3*(2*i+1), 2*(n+1))+(sp.Rational(1, 7) if i == 0 else 0) for i in range(n+1)]
    v = weights(y)
    bad = [m for m in range(2*n+2) if sum(vi*yi**m for vi, yi in zip(v, y)) != I(x**m)]
    assert bad and min(bad) > n
    print(f"n={n}: Gauss nodes exact to degree {2*n+1}, not {2*n+2}; other nodes first fail at degree {min(bad)}")
# converse solved algebraically for n=1: exactness on P_3 forces nodes = zeros of p_2
x0, x1, a0, a1 = sp.symbols('x0 x1 a0 a1')
sol = sp.solve([a0*x0**m+a1*x1**m-I(x**m) for m in range(4)], [x0, x1, a0, a1], dict=True)
for S in sol:
    P = sp.expand((x-S[x0])*(x-S[x1])); assert sp.simplify(I(P)) == 0 and sp.simplify(I(P*x)) == 0
print("n=1: all", len(sol), "solutions of the exactness equations have nodes at zeros of p_2 = x^2-3x+3/2")
print("PASS")
