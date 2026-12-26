"""Exhaustive/random tests over GF(p), enumerating functionals, subspaces and images as sets."""
import itertools, random
random.seed(8)
def vecs(n,p): return list(itertools.product(range(p),repeat=n))
def dot(a,b,p): return sum(x*y for x,y in zip(a,b))%p
def span(gens,n,p):
    S={(0,)*n}
    for g in gens:
        if g not in S: S={tuple((a+c*b)%p for a,b in zip(s,g)) for s in S for c in range(p)}
    return S
def dim(S,p):
    d=0
    while p**d<len(S): d+=1
    assert p**d==len(S); return d
def ann(S,n,p): return {f for f in vecs(n,p) if all(dot(f,s,p)==0 for s in S)}
cnt=0
for p in (2,3):
  for _ in range(150):
    n,m=random.randint(1,4 if p==2 else 3),random.randint(1,3)
    A=[[random.randrange(p)*(random.random()<.6) for _ in range(n)] for _ in range(m)]   # V=F^n -> W=F^m
    ap=lambda v:tuple(dot(r,v,p) for r in A)
    im={ap(v) for v in vecs(n,p)}; ker={v for v in vecs(n,p) if not any(ap(v))}
    # alpha*(g)=g∘alpha, computed from its values on basis vectors
    E=[tuple(int(i==j) for i in range(n)) for j in range(n)]
    st={g:tuple(dot(g,ap(e),p) for e in E) for g in vecs(m,p)}
    assert {g for g in st if not any(st[g])}==ann(im,m,p)
    assert set(st.values())==ann(ker,n,p)
    for S in (ker,):
        a=ann(S,n,p); assert dim(a,p)==n-dim(S,p); assert (len(S)==p**n) or any(any(f) for f in a)
        # Q*: functionals constant on cosets = U°;  J*: restrictions of V* to U number |V*|/|U°| = |U*|
        assert len({tuple(dot(f,s,p) for s in sorted(S)) for f in vecs(n,p)})==p**n//len(a)==len(S)
    cnt+=1
print("(a) dual map kernel/image, annihilator dimension, quotient/subspace duals:",cnt,"maps ok")
cnt=0
for p,n in ((2,4),(3,3)):
    V=vecs(n,p)
    for k in range(0,n+1):
        for _ in range(25):
            qs=[random.choice(V) for _ in range(k)]; ind=len(span(qs,n,p))==p**k
            image={tuple(dot(q,x,p) for q in qs) for x in V}
            assert (len(image)==p**k)==ind
            if not ind: continue
            K=[x for x in V if all(dot(q,x,p)==0 for q in qs)]
            assert {f for f in V if all(dot(f,x,p)==0 for x in K)}==span(qs,n,p); cnt+=1
print("(b) surjectivity and span criterion:",cnt,"independent families ok (n=0 family included)")
print("ALL PASSED")
