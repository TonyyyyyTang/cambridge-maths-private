from sympy import *
import random
random.seed(3)
x=symbols('x')
A=Matrix([[0,1],[0,0]]);B=Matrix([[0,0],[0,1]])
assert A*B==A and (B*A).is_zero_matrix and (A*A).is_zero_matrix
R=lambda n,r:Matrix(n,r,lambda i,j:random.randint(-2,2))
def ranks(M,l): # Jordan data at l
    N=M-l*eye(M.rows); return [(N**k).rank() for k in range(1,M.rows+1)]
for _ in range(20):
    n=random.randint(2,4); A=R(n,1)*R(1,n)+R(n,n-1)*R(n-1,n); B=R(n,n)
    assert expand((A*B).charpoly(x).as_expr()-(B*A).charpoly(x).as_expr())==0
# AB diagonalizable with BA not: A=P S, B=T P^-1 with ST diagonal, TS not
bad=0
S=Matrix([[1,0,0,0],[0,2,0,0],[0,0,0,1],[0,0,0,0]]); T=diag(1,-1,0,1)
S=S; T=T
for _ in range(10):
    P=R(4,4); Q=R(4,4)
    if P.det()==0 or Q.det()==0: continue
    # want AB diagonalizable, BA not: AB ~ T S' type
    B=P*S*Q.inv(); A=Q*T*P.inv()       # AB = Q T S Q^-1, BA = P S T P^-1
    TS,ST=T*S,S*T
    AB,BA=A*B,B*A
    assert AB.is_diagonalizable()
    bad+= not BA.is_diagonalizable()
    X,Y=AB**2,BA**2
    for l in set(X.eigenvals())|set(Y.eigenvals()): assert ranks(X,l)==ranks(Y,l)
    p=prod([(BA-l*eye(4)) for l in AB.eigenvals()],start=eye(4))
    assert (BA*p).is_zero_matrix
assert bad>0
print("PASS: char polys agree; example; xp(x) kills BA; squares conjugate;",bad,"cases with BA not diagonalizable")
