import sympy as sp
import random
x,y=sp.symbols('x y',real=True)
A=sp.Matrix([[1,0],[1,1],[0,1]]); w=sp.Matrix([1,2,3])
assert A.T*A==sp.Matrix([[2,1],[1,2]]) and A.T*w==sp.Matrix([3,5])
v=(A.T*A).LUsolve(A.T*w); assert v==sp.Matrix([sp.Rational(1,3),sp.Rational(7,3)])
r=A*v-w; assert A.T*r==sp.zeros(2,1) and r.dot(r)==sp.Rational(4,3)
assert sp.Matrix.hstack(A,w).rank()==3  # inconsistent
f=sum(e**2 for e in (A*sp.Matrix([x,y])-w))
assert sp.solve([sp.diff(f,x),sp.diff(f,y)],[x,y])=={x:v[0],y:v[1]}
assert sp.hessian(f,(x,y)).is_positive_definite
# expansion used in the proof
assert sp.expand(f-sp.Rational(4,3)-sum(e**2 for e in A*(sp.Matrix([x,y])-v)))==0
random.seed(1)
# Im(A) = Ker(A^T)^perp, including rank-deficient A and zero map
for m,n,k in [(3,2,2),(4,3,2),(4,3,1),(2,4,2),(3,3,0),(3,3,3)]:
    B=sp.zeros(m,n)
    if k: B=sp.Matrix(m,k,lambda i,j:random.randint(-3,3))*sp.Matrix(k,n,lambda i,j:random.randint(-3,3))
    K=B.T.nullspace()
    P=sp.Matrix.hstack(*K).T.nullspace() if K else [sp.eye(m)[:,i] for i in range(m)]
    assert len(P)==B.rank()
    if P: assert sp.Matrix.hstack(B,*P).rank()==B.rank()
print("PASS: least-squares solution (1/3, 7/3), minimum 4/3; Im=Ker(adj)^perp on samples")
