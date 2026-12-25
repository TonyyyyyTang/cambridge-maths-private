import itertools, random, math
random.seed(3); tot=0
# every strictly distance-decreasing self-map of random finite (compact) metric spaces has exactly one fixed point
for _ in range(300):
    n=random.randint(1,5); d=[[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i): d[i][j]=d[j][i]=random.randint(1,9)
    for k,i,j in itertools.product(range(n),repeat=3): d[i][j]=min(d[i][j],d[i][k]+d[k][j])
    for f in itertools.product(range(n),repeat=n):
        if all(d[f[i]][f[j]]<d[i][j] for i in range(n) for j in range(i)):
            tot+=1; assert sum(f[i]==i for i in range(n))==1
            assert all(abs(d[i][f[i]]-d[j][f[j]])<=2*d[i][j] for i in range(n) for j in range(n))
print("maps tested:",tot)
# compactness needed: f(x)=x+1+exp(-x) on [0,oo) decreases distances but h=1
g=lambda x:x+1+math.exp(-x)
for _ in range(10000):
    a,b=random.uniform(0,8),random.uniform(0,8)
    if abs(a-b)>1e-3: assert abs(g(a)-g(b))<abs(a-b)
print("non-compact example: displacement >= 1, no fixed point")
