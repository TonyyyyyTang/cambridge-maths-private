"""dim V* = dim V: dual basis computed explicitly for random bases of Q^n."""
import random
import sympy as sp
random.seed(1)
cases = 0
for n in range(1, 6):
    for _ in range(5):
        while True:
            P = sp.Matrix(n, n, lambda i, j: random.randint(-4, 4))
            if P.det() != 0:
                break
        # columns of P: basis e_j of V = Q^n; rows of P^-1: the functionals e_i^*
        D = P.inv()
        assert D * P == sp.eye(n)                      # e_i^*(e_j) = delta_ij
        assert D.rank() == n                           # independent
        f = sp.Matrix(1, n, lambda i, j: random.randint(-9, 9))
        coeffs = f * P                                 # f(e_i)
        assert coeffs * D == f                         # f = sum f(e_i) e_i^*
        cases += 1
print(f"PASS: dual basis relations, independence and spanning verified in {cases} random cases")
