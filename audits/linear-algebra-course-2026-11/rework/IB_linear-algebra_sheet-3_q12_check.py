"""p(l)=det(A+lB): p(i)=det C, real, degree<=n. Real similarity recovered from a complex one."""
import random
import sympy as sp
random.seed(4)
l = sp.symbols('l')
rnd = lambda n, h=2: sp.Matrix(n, n, lambda i, j: random.randint(-h, h))
done = 0
# Singular A and singular B with C invertible: a suitable lambda really has to be chosen.
A, B = sp.diag(1, 0), sp.diag(0, 1)
assert A.det() == 0 and B.det() == 0 and (A + sp.I*B).det() != 0 and (A + B).det() != 0
for n in range(1, 4):
    k = 0
    while k < 6:
        # a complex C intertwining real P and Q: C = D0 * (complex polynomial in P), Q = D0 P D0^-1
        D0, P = rnd(n), rnd(n)
        if D0.det() == 0:
            continue
        Qm = D0 * P * D0.inv()
        Z = (rnd(1)[0] + sp.I*rnd(1)[0])*sp.eye(n) + (rnd(1)[0] + sp.I*rnd(1)[0])*P
        C = (D0 * Z).applyfunc(sp.expand)
        if sp.expand(C.det()) == 0:
            continue
        A, B = C.applyfunc(sp.re), C.applyfunc(sp.im)
        assert (C*P - Qm*C).applyfunc(sp.expand) == sp.zeros(n)
        assert A*P == Qm*A and B*P == Qm*B
        p = sp.Poly((A + l*B).det(method='berkowitz'), l)
        assert p.degree() <= n and all(c.is_real for c in p.all_coeffs())
        assert sp.expand(p.eval(sp.I) - C.det()) == 0 and not p.is_zero
        good = [m for m in range(n + 1) if p.eval(m) != 0]   # at most n roots, so some m in 0..n works
        assert good
        D = A + good[0]*B
        assert D.det() != 0 and D * P * D.inv() == Qm
        k += 1; done += 1
print(f"PASS: p(i)=det C, real lambda in 0..n found, and real similarity D P D^-1 = Q verified in {done} cases")
