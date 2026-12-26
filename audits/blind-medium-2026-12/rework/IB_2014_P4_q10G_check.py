from sympy import *
import random
random.seed(1)
R=lambda a,b:Matrix(a,b,lambda i,j:random.randint(-3,3))
for _ in range(40):
    m,n,r=random.randint(1,5),random.randint(1,5),random.randint(1,4)
    M=R(m,r)*R(r,n)              # alpha: R^n->R^m ; dual = M^T on coordinate columns
    assert M.rank()==M.T.rank()
    K=M.nullspace()
    # ker alpha* = Ann(im alpha)
    kd=M.T.nullspace(); assert len(kd)==m-M.rank() and all((t.T*M).is_zero_matrix for t in kd)
    # im alpha* = Ann(ker alpha)
    ann=(Matrix.hstack(*K).T.nullspace() if K else [eye(n)[:,i] for i in range(n)])
    im=M.T.columnspace()
    assert len(ann)==len(im)==n-len(K)
    if im: assert Matrix.hstack(*(im+ann)).rank()==len(im)
# dual basis: rows of inverse
P=R(4,4)
while P.det()==0:P=R(4,4)
assert P.inv()*P==eye(4)
# evaluation at 1 vs span of L_0..L_{N-1}: X^N separates
for N in range(1,8):
    L=eye(N+1)[:N,:]; ev=ones(1,N+1)
    assert L.rank()==N and L.col_join(ev).rank()==N+1
print("PASS: ranks, kernel/image annihilator identities, evaluation at 1 outside span of L_i")
