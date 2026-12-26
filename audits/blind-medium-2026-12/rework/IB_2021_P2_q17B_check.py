import numpy as np
rng=np.random.default_rng(1)
class F:  # operation-counting number
    n=0
    def __init__(s,v): s.v=v
    def _b(op):
        def g(s,o):
            F.n+=1; return F(op(s.v,o.v))
        return g
    __add__=_b(lambda x,y:x+y); __sub__=_b(lambda x,y:x-y); __mul__=_b(lambda x,y:x*y); __truediv__=_b(lambda x,y:x/y)
def dot(x,y):
    s=x[0]*y[0]
    for p,q in zip(x[1:],y[1:]): s=s+p*q
    return s
def left(A,u,w):   # (I-w u^T)A
    n=len(A); v=[dot(u,[A[i][j] for i in range(n)]) for j in range(n)]
    return [[A[i][j]-w[i]*v[j] for j in range(n)] for i in range(n)]
def right(A,u,w):  # A(I-u w^T)
    n=len(A); v=[dot(A[i],u) for i in range(n)]
    return [[A[i][j]-v[i]*w[j] for j in range(n)] for i in range(n)]
wrap=lambda A:[[F(float(x)) for x in r] for r in A]
val=lambda A:np.array([[x.v for x in r] for r in A])
def wvec(u):
    d=dot(u,u); c=F(2.)/d; return [c*x for x in u]
for n in (5,10,20,40):
    A=rng.normal(size=(n,n)); u=rng.normal(size=n); H=np.eye(n)-2*np.outer(u,u)/(u@u)
    assert np.allclose(H,H.T) and np.allclose(H@H,np.eye(n))
    F.n=0; U=[F(x) for x in u]; W=wvec(U); B=right(left(wrap(A),U,W),U,W)
    print('n',n,'HAH ops',F.n,'formula 8n^2+n',8*n*n+n); assert F.n==8*n*n+n
    assert np.allclose(val(B),H@A@np.linalg.inv(H))
def hess(A):
    n=len(A); T=wrap(A); Q=wrap(np.eye(n))
    for k in range(n-2):
        x=[T[i][k] for i in range(k+1,n)]
        g=np.sqrt(dot(x,x).v); F.n+=1
        if all(z.v==0 for z in x[1:]): continue
        u=[F(0.)]*(k+1)+x; u[k+1]=x[0]+F(g if x[0].v>=0 else -g)
        w=wvec(u); T=right(left(T,u,w),u,w); Q=left(Q,u,w)
    return val(T),val(Q)
prev=None
for n in (1,2,3,6,12,24,48):
    A=rng.normal(size=(n,n))
    if n==6: A[2:,0]=0; A[:,3]=0
    F.n=0; T,Q=hess(A)
    assert np.allclose(Q@Q.T,np.eye(n)) and np.allclose(Q@A@Q.T,T) and np.allclose(np.tril(T,-2),0)
    print('n',n,'Hessenberg ops/n^3',F.n/n**3); assert F.n<=13*n**3+10
print('PASS')
