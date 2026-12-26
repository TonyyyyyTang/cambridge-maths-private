import sympy as sp, random
t=sp.symbols('t')
M=[sp.Matrix([[1,1,0,0],[0,1,0,1],[0,0,1,1],[0,0,0,1]]),
   sp.Matrix([[-1,-1,1,0],[0,-1,0,1],[0,0,-1,1],[0,0,0,-1]]),
   sp.Matrix([[3,0,0,0],[3,3,0,0],[9,6,3,0],[15,12,9,3]])]
J=lambda l,k: sp.Matrix(k,k,lambda i,j: l if i==j else int(j==i+1))
exp=[(1,[3,1]),(-1,[2,2]),(3,[4])]
for A,(l,bl) in zip(M,exp):
    N=A-l*sp.eye(4); r=[(N**k).rank() for k in range(5)]
    T=sp.diag(*[J(l,k) for k in bl]); NT=T-l*sp.eye(4)
    assert r==[(NT**k).rank() for k in range(5)]; P,JJ=A.jordan_form(); assert P*JJ*P.inv()==A
    print("eigenvalue",l,"ranks of powers of A-l:",r,"blocks",bl)
def minpoly(A):
    n=A.rows; vs=[]; X=sp.eye(n)
    for k in range(n+1):
        vs.append(sp.Matrix(n*n,1,list(X))); K=sp.Matrix.hstack(*vs).nullspace()
        if K: c=K[0]/K[0][k]; return sp.expand(sum(c[i]*t**i for i in range(k+1)))
        X=(X*A).applyfunc(sp.expand)
random.seed(3); i=sp.I
def case(bl,power=None):
    T=sp.diag(*[J(l,k) for l,k in bl]); n=T.rows; pw=power or n
    U=sp.eye(n)
    for _ in range(4):
        a,b=random.sample(range(n),2) if n>1 else (0,0)
        if a!=b: E=sp.eye(n); E[a,b]=random.choice([1,-1]); U=U*E
    A=(U*T*U.inv()).applyfunc(sp.expand); B=sp.eye(n)
    for _ in range(pw): B=(B*A).applyfunc(sp.expand)
    ch=sp.expand(sp.prod([(t-sp.expand(l**pw))**k for l,k in bl]))
    d={}
    for l,k in bl: m=sp.expand(l**pw); d[m]=max(d.get(m,0),k)
    mp=sp.expand(sp.prod([(t-m)**k for m,k in d.items()]))
    assert sp.expand(B.charpoly(t).as_expr()-ch)==0 and sp.expand(minpoly(B)-mp)==0
    return sp.factor(minpoly(A)),sp.factor(mp)
for bl in ([(1,1),(-1,1)],[(1,2),(-1,1),(2,1)],[(i,2),(-i,1),(1,1)],[(2,3),(-2,1)],[(1,2),(-1,2)],[(3,2),(1,1)],[(2,1),(2,2),(-1,1)]):
    a,b=case(bl); print("blocks",bl,": m_A =",a,"-> m_{A^n} =",b)
N=J(0,2); print("singular J_2(0): m_A = t**2 but m_{A^2} =",minpoly(N**2),"(invertibility needed)")
print("ALL PASSED")
