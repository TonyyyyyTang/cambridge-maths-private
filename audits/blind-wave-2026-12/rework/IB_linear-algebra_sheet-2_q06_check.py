import itertools,random
def minor(M,i,j): return [r[:j]+r[j+1:] for k,r in enumerate(M) if k!=i]
def det(M):
    if not M: return 1
    return sum((-1)**j*M[0][j]*det(minor(M,0,j)) for j in range(len(M)))
def adj(M,p):
    n=len(M); return [[(-1)**(i+j)*det(minor(M,j,i))%p for j in range(n)] for i in range(n)]
def mul(A,B,p): return [[sum(a*b for a,b in zip(r,c))%p for c in zip(*B)] for r in A]
def rk(M,p):
    M=[r[:] for r in M]; r=0; n=len(M)
    for c in range(n):
        k=next((i for i in range(r,n) if M[i][c]%p),None)
        if k is None: continue
        M[r],M[k]=M[k],M[r]; iv=pow(M[r][c],-1,p); M[r]=[x*iv%p for x in M[r]]
        for i in range(n):
            if i!=r: M[i]=[(x-M[i][c]*y)%p for x,y in zip(M[i],M[r])]
        r+=1
    return r
def one(A,p):
    n=len(A); d=det(A)%p; a=adj(A,p); r=rk(A,p)
    assert rk(a,p)==(n if r==n else 1 if r==n-1 else 0)
    assert det(a)%p==pow(d,n-1,p)
    e=pow(d,n-2) if n>2 else 1
    assert adj(a,p)==[[e*x%p for x in row] for row in A]
def mats(n,p): return [[list(t[i*n:(i+1)*n]) for i in range(n)] for t in itertools.product(range(p),repeat=n*n)]
for n,p in ((2,2),(2,3),(3,2)):
    L=mats(n,p); ad=[adj(A,p) for A in L]
    for A in L: one(A,p)
    pairs=itertools.product(range(len(L)),repeat=2)
    c=0
    for i,j in pairs:
        assert adj(mul(L[i],L[j],p),p)==mul(ad[j],ad[i],p); c+=1
    print(f'n={n}, F_{p}: all {len(L)} matrices, all {c} pairs OK')
random.seed(1); p=10007; cnt={}
for _ in range(400):
    n=4; r1,r2=random.randint(0,4),random.randint(0,4)
    def low(r): 
        X=[[random.randrange(p) if j<r else 0 for j in range(n)] for i in range(n)]
        return mul(X,[[random.randrange(p) for _ in range(n)] for _ in range(n)],p)
    A,B=low(r1),low(r2); one(A,p); cnt[rk(A,p)]=cnt.get(rk(A,p),0)+1
    assert adj(mul(A,B,p),p)==mul(adj(B,p),adj(A,p),p)
print('n=4, F_10007 random, ranks',dict(sorted(cnt.items())),'OK')
