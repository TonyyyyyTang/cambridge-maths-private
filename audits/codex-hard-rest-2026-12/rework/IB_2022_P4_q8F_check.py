import numpy as np, itertools, random
rk=lambda M: int(np.linalg.matrix_rank(M)) if M.size else 0
def E(n,idx): 
    M=np.zeros((n,n)); 
    for i in idx: M[i,i]=1
    return M
def ds(bl,n):
    A=np.zeros((n,n));B=np.zeros((n,n));p=0
    for x,y in bl:
        k=len(x);A[p:p+k,p:p+k]=x;B[p:p+k,p:p+k]=y;p+=k
    assert p<=n
    return A,B
def both(n,a,b):
    if a<b:
        A,B=both(n,b,a); return B.T,A.T
    c=max(a+b-n,0)
    one=([[1]],[[1]]); two=([[0,0],[1,1]],[[1,0],[0,0]]); al=([[1]],[[0]])
    return ds([one]*c+[two]*(b-c)+[al]*(a-b),n)
cnt=0
for n in range(1,8):
  for a in range(n+1):
    for b in range(n+1):
      first=lambda k:E(n,range(k)); last=lambda k:E(n,range(n-k,n))
      A,B=first(a),-first(b); assert rk(A+B)==abs(a-b)
      A,B=first(a),last(b);  assert rk(A+B)==min(a+b,n) and rk(A@B)==max(a+b-n,0)
      A,B=first(a),first(b); assert rk(A@B)==min(a,b)
      A,B=both(n,a,b)
      assert (rk(A),rk(B),rk(A+B),rk(A@B))==(a,b,min(a+b,n),min(a,b)); cnt+=1
rng=np.random.default_rng(1)
for _ in range(20000):
    n=rng.integers(1,6); A,B=[(rng.integers(-1,2,(n,n))*(rng.random((n,n))<rng.random())).astype(float) for _ in 'ab']
    a,b,s,p=rk(A),rk(B),rk(A+B),rk(A@B)
    assert abs(a-b)<=s<=min(a+b,n) and max(a+b-n,0)<=p<=min(a,b)
print(cnt,"triples (n,a,b): four bounds and simultaneous upper bounds attained; 20000 random pairs satisfy the inequalities")
print("F_2, n=1, a=b=1: alpha=beta=1, alpha+beta =",(1+1)%2,"-> rank 0, bound 1 not attained")
