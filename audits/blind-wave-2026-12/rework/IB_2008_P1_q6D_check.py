import sympy as sp, numpy as np
A=sp.Matrix([[1,-1,2],[-1,3,1],[2,1,3]])
a,b,c,d1,d2,d3=sp.symbols('a b c d1 d2 d3')
L=sp.Matrix([[1,0,0],[a,1,0],[b,c,1]]);D=sp.diag(d1,d2,d3)
s=sp.solve(list(L*D*L.T-A),[a,b,c,d1,d2,d3],dict=True); print(s)
R=sp.Rational
assert s==[{a:-1,b:2,c:R(3,2),d1:1,d2:2,d3:R(-11,2)}]
assert A.det()==-11 and [A[:k,:k].det() for k in (1,2)]==[1,2]
v=sp.Matrix([-R(7,2),-R(3,2),1]); assert (v.T*A*v)[0]==-R(11,2)
print("eigenvalues of A",np.linalg.eigvalsh(np.array(A,float)))
rng=np.random.default_rng(0)
for _ in range(200):
    m=rng.integers(1,7);l=np.tril(rng.normal(size=(m,m)),-1)+np.eye(m)
    np.linalg.cholesky(l@np.diag(rng.uniform(.1,3,m))@l.T)
print("unique factorisation confirmed; v^T A v=-11/2; 200 random LDL^T with D>0 are positive definite")
