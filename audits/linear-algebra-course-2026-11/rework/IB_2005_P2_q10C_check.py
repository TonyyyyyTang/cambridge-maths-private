from itertools import permutations
from sympy import Matrix, I, eye, diag, symbols, simplify, prod, factor, zeros
from sympy.combinatorics import Permutation

def leib(M):
    n = M.rows
    return sum(Permutation(list(s)).signature() * prod([M[s[j], j] for j in range(n)])
               for s in permutations(range(n)))

def adj(M):
    n = M.rows
    if n == 1:
        return Matrix([[1]])
    C = Matrix(n, n, lambda i, j: (-1)**(i + j) * leib(M.minor_submatrix(i, j)))
    return C.T

# (i) generic symbolic matrices, n = 1, 2, 3, 4, from the definitions used in the proof
for n in range(1, 5):
    M = Matrix(n, n, symbols(f'a:{n*n}'))
    D = (adj(M) * M - leib(M) * eye(n)).expand()
    assert D == zeros(n, n)

# (ii)
A = Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,0,0,0]])
t = symbols('t')
assert ((t*eye(4) - A).det() - (t**4 - 1)).expand() == 0
lams = [1, -1, I, -I]
vecs = {1: (1,1,1,1), -1: (1,-1,1,-1), I: (1,I,-1,-I), -I: (1,-I,-1,I)}
for l in lams:
    v = Matrix(vecs[l])
    assert (A*v - l*v).expand() == zeros(4, 1) and v != zeros(4, 1)
    assert len((A - l*eye(4)).nullspace()) == 1
P = Matrix.hstack(*[Matrix(vecs[l]) for l in lams])
assert simplify(P.det()) != 0
assert (P.inv()*A*P).applyfunc(simplify) == diag(*lams)
print("PASS IB/2005/P2/q10C: adj(A)A=det(A)I for n=1..4 generic; char poly t^4-1; eigenvectors; P^-1AP=diag(1,-1,i,-i)")
