import sympy as sp, random
A=sp.Matrix([[2,1,1],[4,1,0],[-2,2,1]]); h=sp.Rational
def lup(A):
    n=A.rows;U=A.copy();L=sp.zeros(n);p=list(range(n))
    for k in range(n):
        r=max(range(k,n),key=lambda i:abs(U[i,k])); assert U[r,k]!=0
        U.row_swap(k,r);L.row_swap(k,r);p[k],p[r]=p[r],p[k]
        L[k,k]=1
        for i in range(k+1,n):
            L[i,k]=U[i,k]/U[k,k]; U[i,:]=U[i,:]-L[i,k]*U[k,:]
    return p,L,U
p,L,U=lup(A); print(p,L,U)
P=sp.Matrix([[0,1,0],[0,0,1],[1,0,0]])
L0=sp.Matrix([[1,0,0],[-h(1,2),1,0],[h(1,2),h(1,5),1]]);U0=sp.Matrix([[4,1,0],[0,h(5,2),1],[0,0,h(4,5)]])
assert P*A==L0*U0 and (L,U)==(L0,U0) and p==[1,2,0] and A.det()==8
random.seed(1);c=0
while c<200:                                       # part (b): never breaks down on nonsingular matrices
    n=random.randint(2,5);M=sp.Matrix(n,n,lambda i,j:random.randint(-1,1))
    if M.det()==0: continue
    q,l,u=lup(M); assert M.extract(q,list(range(n)))==l*u and all(abs(e)<=1 for e in l); c+=1
print("all checks passed; 200 random nonsingular matrices factorised")
