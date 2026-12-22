"""q10: spin-1/2 matrices."""
import sympy as sp
h = sp.symbols('hbar', positive=True); I = sp.I
S = [h/2*sp.Matrix([[0, 1], [1, 0]]), h/2*sp.Matrix([[0, -I], [I, 0]]), h/2*sp.Matrix([[1, 0], [0, -1]])]
for i in range(3):
    for j in range(3):
        rhs = sum((I*h*sp.LeviCivita(i, j, k)*S[k] for k in range(3)), sp.zeros(2))
        assert sp.expand(S[i]*S[j]-S[j]*S[i]-rhs) == sp.zeros(2)
S2 = sum((s*s for s in S), sp.zeros(2))
assert sp.expand(S2 - sp.Rational(3, 4)*h**2*sp.eye(2)) == sp.zeros(2)
s = sp.Rational(1, 2)
for v, sg in ((sp.Matrix([1, 0]), 1), (sp.Matrix([0, 1]), -1)):
    assert S[2]*v == sg*h*s*v and sp.expand(S2*v - h**2*s*(s+1)*v) == sp.zeros(2, 1)
print("[S_i,S_j]=i hbar eps_ijk S_k; S^2=(3/4)hbar^2 I; s=1/2")
print("PASS q10")
