import sympy as sp, random
random.seed(1); t=sp.symbols('t')
def J(l,n): return sp.Matrix(n,n,lambda i,j:l if i==j else int(j==i+1))
A0=sp.diag(J(2,3),J(2,2),J(-1,1)); n=6
P=sp.eye(n)+sp.Matrix(n,n,lambda i,j:random.randint(-1,1) if i<j else 0); A=P*A0*P.inv()
br=lambda X,Y:X*Y-Y*X
# solve [[B,A],A]=0 for B as a linear system, then take a random solution
cols=[]
for i in range(n):
    for j in range(n):
        E=sp.zeros(n);E[i,j]=1; cols.append(list(br(br(E,A),A)))
ker=sp.Matrix(cols).T.nullspace(); B=sp.zeros(n)
for v in ker: B+=random.randint(-3,3)*sp.Matrix(n,n,list(v))
C=br(B,A); assert C!=sp.zeros(n) and br(C,A)==sp.zeros(n)
def ev(p,M):
    R=sp.zeros(M.rows)
    for co in sp.Poly(p,t).all_coeffs(): R=R*M+co*sp.eye(M.rows)
    return R
X,Y,Z=[sp.Matrix(3,3,lambda i,j:random.randint(-5,5)) for _ in range(3)]
assert br(X,Y*Z)==br(X,Y)*Z+Y*br(X,Z)
for phi in (sp.Integer(1),t**5-3*t**2+t,(t-1)**7): assert br(B,ev(phi,A))==ev(sp.diff(phi,t),A)*C
chi=(t*sp.eye(n)-A).det(method='berkowitz'); assert ev(chi,A)==sp.zeros(n)
for name,f in (('char',chi),('min',(t-2)**3*(t+1))):
    assert ev(f,A)==sp.zeros(n)
    for k in range(0,sp.degree(f,t)+1): assert ev(sp.diff(f,t,k),A)*C**(2**k-1)==sp.zeros(n)
    print(name,sp.factor(f),"f^(k)(A)C^(2^k-1)=0 for all k; f'(A) zero?",ev(sp.diff(f,t),A)==sp.zeros(n))
print('nilpotency index of C:',next(i for i in range(1,n+1) if C**i==sp.zeros(n)))
