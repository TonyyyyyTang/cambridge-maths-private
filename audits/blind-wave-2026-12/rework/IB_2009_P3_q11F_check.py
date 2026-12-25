"""Exhaustive finite test in Z/n and Z/a x Z/b: ideals maximal among those disjoint from a
multiplicatively closed S are prime, and for every ideal I disjoint from S there is a prime P
containing I and missing S (so R -> Frac(R/P) is the required map)."""
from itertools import product
def ring(mods):
    E=list(product(*[range(m) for m in mods]))
    add=lambda a,b:tuple((x+y)%m for x,y,m in zip(a,b,mods))
    mul=lambda a,b:tuple((x*y)%m for x,y,m in zip(a,b,mods))
    return E,add,mul
def closure(gens,E,mul,one):
    S={one}|set(gens)
    while True:
        T=S|{mul(a,b) for a in S for b in S}
        if T==S: return frozenset(S)
        S=T
cases=0
for mods in [(n,) for n in range(2,31)]+[(2,2),(2,4),(3,4),(4,4),(2,6),(2,2,2),(2,2,3)]:
    E,add,mul=ring(mods); one=tuple(1%m for m in mods)
    # these rings are principal ideal rings
    ideals={frozenset(mul(r,a) for r in E) for a in E}
    prime=lambda P: len(P)<len(E) and all(a in P or b in P for a in E for b in E if mul(a,b) in P)
    pr={I:prime(I) for I in ideals}
    Ss={closure(g,E,mul,one) for g in product(E,repeat=2)}
    for S in Ss:
        dis=[I for I in ideals if not I&S]
        for I in dis:
            cases+=1
            if not any(I<J for J in dis): assert pr[I],(mods,S,I)
            assert any(pr[P] and I<=P and not P&S for P in ideals)
print("PASS", cases, "(ideal, S) pairs")
