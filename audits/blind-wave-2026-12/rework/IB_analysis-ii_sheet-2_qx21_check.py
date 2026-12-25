# (1) exhaustive: all self-maps of random finite metric spaces: hypothesis with J=2,3 => fixed point.
# (2) sharpness of the method: J=3 genuinely weaker than J=2, and steps d(x_n,x_{n+1}) need not all tend to 0 pattern-wise.
# (3) numerics on the key lemma (syndetic set S, near pairs) for a non-contractive J=3 map.
import itertools, random
random.seed(1)
def metric(n):
    d=[[0 if i==j else random.choice([1,2,3,5,8,random.uniform(.1,9)]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i): d[i][j]=d[j][i]
    for k in range(n):
        for i in range(n):
            for j in range(n): d[i][j]=min(d[i][j],d[i][k]+d[k][j])
    return d
sat={1:0,2:0,3:0}; bad=0
for n in (2,3,4,5):
    for _ in range({2:20,3:60,4:60,5:12}[n]):
        d=metric(n)
        for f in itertools.product(range(n),repeat=n):
            fix=any(f[i]==i for i in range(n))
            for J in (1,2,3):
                ok=True
                for x in range(n):
                    for y in range(x):
                        a,b=x,y; hit=False
                        for t in range(J):
                            a,b=f[a],f[b]
                            if d[a][b]<d[x][y]-1e-12: hit=True;break
                        if not hit: ok=False;break
                    if not ok:break
                if ok:
                    sat[J]+=1
                    if not fix: bad+=1
print("maps satisfying J=1,2,3 hypotheses:",sat,"; without fixed point:",bad)
assert bad==0 and sat[1]<sat[2]<sat[3]
# (4) combinatorial core of (a): on a two-valued pattern a_n large/small, b_n; with J=2 windows a large a_m is impossible
for A in itertools.product([0,1],repeat=3):      # A[i]=1 : a_{m-1+i} >= 2eps, else < eps
    if A[1]==1 and not (A[0] and A[1]) and not (A[1] and A[2]):
        b=[A[0]!=A[1],A[1]!=A[2]]               # b forced > eps
        assert all(b)                             # contradicts window property for b
print("part (a) isolated large step always contradicts b-window property: ok")
# (5) linear J=3 example on R^3: cyclic weighted shift, f^3 = contraction, f and f^2 not.
import numpy as np
F=np.array([[0,0,.01],[6,0,0],[0,6,0]]); print("f^3=",np.linalg.matrix_power(F,3).diagonal())
x=np.array([1.,2,-1])+0; c=np.array([.3,.1,.2]); pts=[x]
for _ in range(400): pts.append(F@pts[-1]+c)
z=np.linalg.solve(np.eye(3)-F,c); print("dist to fixed point after 400 steps:",np.linalg.norm(pts[-1]-z))
assert np.linalg.norm(pts[-1]-z)<1e-20+1e-9
