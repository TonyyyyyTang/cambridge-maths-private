from sympy import *
import random
random.seed(2)
R=lambda a,b:Matrix(a,b,lambda i,j:random.randint(-2,2))
x=symbols('x')
def normal(X):
    n,m=X.shape; piv=X.rref()[1]; r=len(piv)
    P=Matrix.hstack(*([eye(m)[:,j] for j in piv]+X.nullspace()))
    c=[X[:,j] for j in piv]+[eye(n)[:,i] for i in range(n)]
    Q=Matrix.hstack(*c).columnspace(); Q=Matrix.hstack(*Q)
    return P,Q,r
inj=non=0
for _ in range(40):
    n,m,k=random.randint(1,4),random.randint(1,4),random.randint(1,3)
    X=R(n,k)*R(k,m); P,Q,r=normal(X)
    assert P.det()!=0 and Q.det()!=0
    J=zeros(n,m)
    for i in range(r): J[i,i]=1
    assert Q.inv()*X*P==J
    B,C,D=R(n,n),R(m,m),R(n,m)
    assert B.row_join(D).col_join(zeros(m,n).row_join(C)).det()==B.det()*C.det()
    A,B=R(n,n),R(m,m)
    L=kronecker_product(eye(m),A)-kronecker_product(B.T,eye(n))
    common=gcd(A.charpoly(x).as_expr(),B.charpoly(x).as_expr()).has(x)
    assert (L.det()==0)==bool(common)
    inj+=not common; non+=bool(common)
print("PASS: normal form, block determinant, injective iff no common eigenvalue;",inj,"disjoint /",non,"common")
assert inj and non
