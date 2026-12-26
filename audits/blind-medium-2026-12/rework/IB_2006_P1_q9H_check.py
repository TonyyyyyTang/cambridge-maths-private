"""Exhaustive test over GF(2) (2x2) and GF(3) (2x2), plus random rank-deficient 3x3, 4x4 over GF(2)."""
import itertools, random
def rank(M,p):
    M=[list(r) for r in M]; n=len(M); r=0
    for c in range(n):
        k=next((i for i in range(r,n) if M[i][c]%p),None)
        if k is None: continue
        M[r],M[k]=M[k],M[r]; inv=pow(M[r][c],-1,p); M[r]=[x*inv%p for x in M[r]]
        for i in range(n):
            if i!=r and M[i][c]: M[i]=[(a-M[i][c]*b)%p for a,b in zip(M[i],M[r])]
        r+=1
    return r
def mul(A,B,p): return [[sum(a*b for a,b in zip(r,c))%p for c in zip(*B)] for r in A]
def add(A,B,p): return [[(a+b)%p for a,b in zip(r,s)] for r,s in zip(A,B)]
def test(A,B,p):
    n=len(A); ra,rb=rank(A,p),rank(B,p); rs=rank(add(A,B,p),p); rp=rank(mul(A,B,p),p)
    assert rs<=ra+rb and n-rp<=2*n-ra-rb
    both=(rs==ra+rb) and (n-rp==2*n-ra-rb); cond=(rs==n) and rp==0
    assert both==cond; return both, (rs==ra+rb)!=(n-rp==2*n-ra-rb)
for p in (2,3):
    ms=[[m[:2],m[2:]] for m in itertools.product(range(p),repeat=4)]
    res=[test(A,B,p) for A in ms for B in ms]
    print(f"GF({p}) 2x2: pairs {len(res)}, both equalities {sum(b for b,_ in res)}, exactly one equality {sum(o for _,o in res)}")
random.seed(1)
for n in (3,4):
    c=0;N=40000
    for _ in range(N):
        A,B=[[[random.randint(0,1) for _ in range(n)] for _ in range(n)] for _ in 'ab']
        if random.random()<.7:   # bias towards low rank / complementary
            k=random.randint(0,n); D=[[int(i==j<k) for j in range(n)] for i in range(n)]
            A=mul(A,D,2); B=mul([[int(i==j>=k) for j in range(n)] for i in range(n)],B,2)
        c+=test(A,B,2)[0]
    print(f"GF(2) {n}x{n}: {N} random pairs, both equalities {c}")
print("ALL PASSED")
