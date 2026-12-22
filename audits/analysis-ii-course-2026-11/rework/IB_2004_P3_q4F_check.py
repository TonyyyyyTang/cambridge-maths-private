"""Finite sanity checks: D is a metric; diagonal separated from off-diagonal points; d != d' caveat."""
import itertools, random
from fractions import Fraction as F
random.seed(4)
def rand_metric(n):
    # integer weights closed under shortest paths, so exact arithmetic
    d=[[0 if i==j else None for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i):
            d[i][j]=d[j][i]=random.randint(1,30)
    for k,i,j in itertools.product(range(n),repeat=3):
        d[i][j]=min(d[i][j],d[i][k]+d[k][j])
    return d
def is_metric(P,m):
    return all((m(u,v)==0)==(u==v) and m(u,v)>=0 and m(u,v)==m(v,u) for u in P for v in P) and \
           all(m(u,w)<=m(u,v)+m(v,w) for u in P for v in P for w in P)
for _ in range(25):
    d,e=rand_metric(5),rand_metric(4)
    P=list(itertools.product(range(5),range(4)))
    assert is_metric(P,lambda u,v:max(d[u[0]][v[0]],e[u[1]][v[1]]))
    # min is not a metric (the test can fail)
    assert not is_metric(P,lambda u,v:min(d[u[0]][v[0]],e[u[1]][v[1]]))
    for x,y in itertools.permutations(range(5),2):
        for z in range(5):
            assert 2*max(d[x][z],d[y][z])>=d[x][y]
# caveat: X = N u {a,b}; d: 1/n -> a, d': 1/n -> b
S=[('n',n) for n in range(1,9)]+['a','b']
def pos(p,zero,far): return F(0) if p==zero else F(2) if p==far else F(1,p[1])
d1=lambda p,q:abs(pos(p,'a','b')-pos(q,'a','b'))
d2=lambda p,q:abs(pos(p,'b','a')-pos(q,'b','a'))
assert is_metric(S,d1) and is_metric(S,d2)
for n in range(1,9):
    assert max(d1(('n',n),'a'),d2(('n',n),'b'))==F(1,n)
print("PASS: metric axioms for max on 25 random products, D((x,y),Delta) >= d(x,y)/2, and the d != d' caveat example")
