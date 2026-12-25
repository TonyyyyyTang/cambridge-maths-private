from itertools import combinations
from math import sqrt,isqrt
f=(1+sqrt(5))/2
V=[]
for s in(1,-1):
    for t in(f,-f): V+=[(0,s,t),(s,t,0),(t,0,s)]
dot=lambda u,v:sum(x*y for x,y in zip(u,v))
adj=lambda i,j:abs(dot(V[i],V[j])-f)<1e-9
E=[e for e in combinations(range(12),2) if adj(*e)]
F=[t for t in combinations(range(12),3) if all(adj(*e) for e in combinations(t,2))]
assert (len(E),len(F))==(30,20)
anti=[next(j for j in range(12) if dot(V[i],V[j])<-f-1.9) for i in range(12)]
cl=[min(i,anti[i]) for i in range(12)]
qV=set(cl);qF={frozenset(cl[i] for i in t) for t in F}
orb={frozenset({frozenset(e),frozenset(anti[i] for i in e)}) for e in E}
pairs=[frozenset(cl[i] for i in list(o)[0]) for o in orb]
print("quotient V,E,F",len(qV),len(orb),len(qF),"chi",len(qV)-len(orb)+len(qF))
assert (len(qV),len(orb),len(qF))==(6,15,10) and len(set(pairs))==15 and all(len(p)==2 for p in pairs) and all(len(t)==3 for t in qF)
for e in pairs: assert sum(e<=t for t in qF)==2
for v in qV: # link is a single 5-cycle => closed surface
    L=[t-{v} for t in qF if v in t]; seen={next(iter(L[0]))}
    for _ in range(6): seen|={x for l in L if l&seen for x in l}
    assert len(L)==5 and len(seen)==5
# inequality equivalence: V>=4 and E=3(V-chi)<=C(V,2)  <=>  V>=(7+sqrt(49-24chi))/2
for chi in range(-60,3):
    for v in range(4,80):
        assert (6*(v-chi)<=v*(v-1))==((2*v-7)>=0 and (2*v-7)**2>=49-24*chi)
print("RP2 bound",(7+sqrt(25))/2,"; exhaustive: no 4- or 5-vertex simplicial closed surface with chi=1")
for n in(4,5):
    T=[frozenset(t) for t in combinations(range(n),3)]
    for m in range(1,1<<len(T)):
        S=[t for i,t in enumerate(T) if m>>i&1]
        if set().union(*S)!=set(range(n)):continue
        ed={}
        for t in S:
            for e in combinations(sorted(t),2): ed[e]=ed.get(e,0)+1
        if all(c==2 for c in ed.values()): assert n-len(ed)+len(S)!=1
print("OK")
