import sympy as sp
from fractions import Fraction as F
def graph(n):
    N=2**n; tri=[((0,0),(N,0),(0,N))]
    for _ in range(n):
        new=[]
        for t in tri:
            m=lambda a,b:((a[0]+b[0])//2,(a[1]+b[1])//2)
            a,b,c=t; new+=[(a,m(a,b),m(a,c)),(m(a,b),b,m(b,c)),(m(a,c),m(b,c),c)]
        tri=new
    adj={}
    for t in tri:
        for u in t:
            for v in t:
                if u!=v: adj.setdefault(u,set()).add(v)
    return adj,(0,0),(N,0),(0,N)
def solve(rows,n):
    for i in range(n):
        p=next(r for r in range(i,n) if rows[r].get(i,0)!=0); rows[i],rows[p]=rows[p],rows[i]
        d=rows[i][i]; rows[i]={j:v/d for j,v in rows[i].items()}
        for r in range(n):
            if r!=i and rows[r].get(i,0)!=0:
                f=rows[r][i]
                for j,v in rows[i].items():
                    w=rows[r].get(j,0)-f*v
                    if w: rows[r][j]=w
                    else: rows[r].pop(j,None)
    return [rows[i].get(n,F(0)) for i in range(n)]
for n in range(1,6):
    adj,A,B,C=graph(n); V=[v for v in adj if v not in(B,C)]; ix={v:i for i,v in enumerate(V)}
    assert all(len(adj[v])==(2 if v in(A,B,C) else 4) for v in adj)
    rows=[]
    for v in V:
        r={ix[v]:F(1),len(V):F(1)}
        for w in adj[v]:
            if w in ix: r[ix[w]]=r.get(ix[w],0)-F(1,len(adj[v]))
        rows.append(r)
    e=solve(rows,len(V))[ix[A]]; print(n,len(adj),e); assert e==5**n
print("ok")
