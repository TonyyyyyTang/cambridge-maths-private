# Hausdorff distance on random finite metric spaces: brute force from the definition.
import itertools, random
from fractions import Fraction as Fr
random.seed(1)
def space(n):
    d=[[0 if i==j else random.randint(1,20) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i): d[i][j]=d[j][i]
    for k in range(n):
        for i in range(n):
            for j in range(n): d[i][j]=min(d[i][j],d[i][k]+d[k][j])
    return d
def E(d,A,r): return {x for x in range(len(d)) if any(d[a][x]<=r for a in A)}
def dH(d,A,B):
    # condition only changes at values taken by d, so the inf is a min over them
    for r in sorted({v for row in d for v in row}):
        if A<=E(d,B,r) and B<=E(d,A,r): return r
asym=False
for _ in range(25):
    n=5; d=space(n)
    S=[set(c) for k in range(1,n+1) for c in itertools.combinations(range(n),k)]
    D=[[dH(d,A,B) for B in S] for A in S]
    N=len(S)
    for i in range(N):
        for j in range(N):
            assert D[i][j]==D[j][i] and (D[i][j]==0)==(i==j)
            for k in range(N): assert D[i][k]<=D[i][j]+D[j][k]
    for x in range(n):
        for y in range(n): assert dH(d,{x},{y})==d[x][y]
        for A in S:   # distance from any singleton to A is at least diam(A)/2
            assert 2*dH(d,{x},A)>=max(d[a][b] for a in A for b in A)
    asym|=any((B<=E(d,A,3))!=(A<=E(d,B,3)) for A in S for B in S)
assert asym
print("metric axioms, isometry, singleton gap diam/2, asymmetry of inclusion: OK")
