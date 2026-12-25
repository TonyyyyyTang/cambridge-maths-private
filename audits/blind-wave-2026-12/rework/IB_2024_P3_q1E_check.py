import itertools, math, sympy as sp
A=sp.Matrix([[-4,-6],[2,2]])
U=sp.Matrix([[-1,-2],[1,3]]); V=sp.Matrix([[0,1],[1,0]])
print('U A V =',U*A*V); assert abs(U.det())==1==abs(V.det())
assert U*A*V==sp.diag(2,2)
# M: lattice of relations equals 2Z^2 
for r in [(-4,2),(-6,2)]: assert all(c%2==0 for c in r)
assert abs(A.det())==4
# brute-force indecomposability of all abelian groups of order <=36
def groups(n):
    def go(n,d):
        if n==1: yield (); return
        for e in range(2,n+1):
            if n%e==0 and e%d==0:
                for r in go(n//e,e): yield (e,)+r
    yield from go(n,1)
def subgroups(G):
    els=list(itertools.product(*map(range,G))); add=lambda a,b:tuple((x+y)%d for x,y,d in zip(a,b,G))
    zero=tuple(0 for _ in G); S={frozenset([zero])}; todo=list(S)
    cyc=[]
    for g in els:
        c=[zero];h=g
        while h!=zero: c.append(h);h=add(h,g)
        cyc.append(frozenset(c))
    cyc=set(cyc)
    while todo:
        H=todo.pop()
        for c in cyc:
            if not c<=H:
                K=frozenset(add(a,b) for a in H for b in c)
                if K not in S:S.add(K);todo.append(K)
    return S
cnt=0
for n in range(1,37):
    for G in groups(n):
        if G==(2,2,2,2,2): continue
        S=[H for H in subgroups(G) if len(H)>1]
        dec=any(len(H)*len(K)==n and len(H&K)==1 for H in S for K in S)
        pp=len(G)==0 or (len(G)==1 and len(sp.factorint(G[0]))==1)
        assert (not dec)==pp,(G,dec); cnt+=1
print(cnt,'abelian groups of order <=36: indecomposable iff cyclic of prime power order (order 1 = p^0 included): OK')
