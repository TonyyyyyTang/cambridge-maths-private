import sympy as sp
x=sp.symbols('x')
def quadblock(be,ga,n):
    M=sp.zeros(2*n)
    for j in range(n):
        M[2*j,2*j]=-be;M[2*j,2*j+1]=1;M[2*j+1,2*j]=-ga
        if j<n-1: M[2*j+1,2*j+2]=1
    return M
# independent computation of multiplication by x on R[x]/(q^n) in basis x q^{n-1},q^{n-1},...,x,1
for be,ga in((0,1),(2,5),(-1,3)):
    q=x**2+be*x+ga
    for n in(1,2,3):
        B=[e*q**j for j in reversed(range(n)) for e in(x,1)]
        co=lambda f:[sp.Poly(f,x).coeff_monomial(x**i) for i in range(2*n)]
        P=sp.Matrix([co(sp.expand(f)) for f in B]).T
        X=sp.Matrix([co(sp.rem(sp.expand(x*f),sp.expand(q**n),x)) for f in B]).T
        assert P.inv()*X==quadblock(be,ga,n)
        A=quadblock(be,ga,n); Q=A**2+be*A+ga*sp.eye(2*n)
        assert Q**n==sp.zeros(2*n) and Q**(n-1)!=sp.zeros(2*n)
        assert sp.expand(A.charpoly(x).as_expr()-q**n)==0
R=sp.Rational
B=sp.Matrix([[0,1,0,0,0,0],[-1,0,1,0,0,0],[0,0,0,1,0,0],[0,0,-1,0,0,0],[0,0,0,0,0,-2],[0,0,0,0,R(1,2),0]])
Q=B**2+sp.eye(6)
print("charpoly",sp.factor(B.charpoly(x).as_expr()),"rank(B^2+1)=",Q.rank(),"(B^2+1)^2=0:",Q**2==sp.zeros(6))
N=sp.diag(quadblock(0,1,2),quadblock(0,1,1))
P=sp.diag(sp.eye(4),sp.Matrix([[0,1],[R(1,2),0]]))
assert P.inv()*B*P==N
print("P^-1 B P =");sp.pprint(N)
C=sp.Matrix([[0,1],[-1,0]])
RJ=sp.diag(sp.Matrix(sp.BlockMatrix([[C,sp.eye(2)],[sp.zeros(2),C]])),C)
q2=RJ**2+sp.eye(6); assert q2.rank()==2 and q2**2==sp.zeros(6)
print("real Jordan variant has the same invariants; all q9E checks passed")
