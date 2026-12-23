"""Blind-audit check for IB/2023/P3/q1E (explicit F_4 and small prime field arithmetic, stdlib only)."""
from itertools import product
INF="inf"
def f4mul(a,b):  # 0,1,2=w,3=w+1
    r=0
    if b&1: r^=a
    if b&2: r^=a<<1
    if r&4: r^=7
    return r
def field(q):
    if q==4: return range(4),(lambda a,b:a^b),f4mul
    return range(q),(lambda a,b:(a+b)%q),(lambda a,b:a*b%q)
def sign(p):
    s=1; seen=set()
    for i in range(len(p)):
        l=0
        while i not in seen: seen.add(i); i=p[i]; l+=1
        if l and l%2==0: s=-s
    return s
for q in (2,3,4,5):
    F,add,mul=field(q)
    neg={a:next(b for b in F if add(a,b)==0) for a in F}
    inv={a:next(b for b in F if mul(a,b)==1) for a in F if a}
    pts=list(F)+[INF]; ix={p:i for i,p in enumerate(pts)}
    def act(g,z):
        a,b,c,d=g
        if z==INF: n,m=a,c
        else: n,m=add(mul(a,z),b),add(mul(c,z),d)
        assert n or m
        return INF if m==0 else mul(n,inv[m])
    GL=[g for g in product(F,repeat=4) if add(mul(g[0],g[3]),neg[mul(g[1],g[2])])]
    assert len(GL)==(q*q-1)*(q*q-q)
    perm={g:tuple(ix[act(g,p)] for p in pts) for g in GL}
    mm=lambda g,h:(add(mul(g[0],h[0]),mul(g[1],h[2])),add(mul(g[0],h[1]),mul(g[1],h[3])),
                   add(mul(g[2],h[0]),mul(g[3],h[2])),add(mul(g[2],h[1]),mul(g[3],h[3])))
    assert all(sorted(p)==list(range(q+1)) for p in perm.values())
    if q<5: assert all(perm[mm(g,h)]==tuple(perm[g][i] for i in perm[h]) for g in GL for h in GL)
    ker=[g for g in GL if perm[g]==tuple(range(q+1))]
    assert sorted(ker)==sorted((a,0,0,a) for a in F if a)
    print("q",q,"|GL2|",len(GL),"kernel = scalars, size",len(ker),"|G|",len(set(perm.values())))
    if q==4:
        assert len(set(perm.values()))==60
        P=[perm[(1,b,0,1)] for b in F]
        print("  phi(P), points 0,1,w,w+1,inf -> indices 0..4:",P,"signs",[sign(p) for p in P])
        assert len(set(P))==4 and all(sign(p)==1 for p in P)
        print("  whole image even:",all(sign(p)==1 for p in perm.values()))
print("ALL CHECKS PASSED")
