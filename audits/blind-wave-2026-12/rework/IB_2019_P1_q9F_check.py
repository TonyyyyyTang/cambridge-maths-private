import random
import sympy as sp
t = sp.symbols('t'); random.seed(1)
for n in range(1, 6):
    A = sp.Matrix(n, n, lambda i, j: random.randint(-4, 4))
    M = t*sp.eye(n) - A
    # adjugate from cofactors directly, n=1 convention adj=(1)
    adj = sp.Matrix(n, n, lambda i, j: (-1)**(i+j)*(M.minor_submatrix(j, i).det() if n > 1 else 1)).applyfunc(sp.expand)
    chi = sp.expand(M.det())
    assert (M*adj - chi*sp.eye(n)).applyfunc(sp.expand) == sp.zeros(n)
    c = [chi.coeff(t, n-j) for j in range(n+1)]
    B = [adj.applyfunc(lambda e: e.coeff(t, n-1-i)) for i in range(n)]
    I = sp.eye(n)
    assert B[0] == I and all(B[i] == A*B[i-1] + c[i]*I for i in range(1, n))
    assert A*B[n-1] + c[n]*I == sp.zeros(n)
    assert sp.expand(sp.diff(chi, t) - adj.trace()) == 0
    # partial derivatives of p
    ts = sp.symbols('t1:%d' % (n+1)); D = sp.diag(*ts) - A; p = sp.expand(D.det())
    for i in range(n):
        m = D.minor_submatrix(i, i).det() if n > 1 else sp.Integer(1)
        assert sp.expand(sp.diff(p, ts[i]) - m) == 0
    # recover c_j from traces only
    T = [None] + [(A**k).trace() for k in range(1, n+1)]
    d = [sp.Integer(1)]
    for j in range(1, n+1):
        d.append(-sum(d[k]*T[j-k] for k in range(j))/sp.Integer(j))
    assert d == c
    print("n =", n, "c =", c, "ok")
# characteristic-p remark: 2x2 over F_2, A=I and A=0 have equal traces of powers, different c_1..c_2
print("mod 2: tr I^k =", 2 % 2, "= tr 0^k, but det I = 1, det 0 = 0")
print("PASS")
