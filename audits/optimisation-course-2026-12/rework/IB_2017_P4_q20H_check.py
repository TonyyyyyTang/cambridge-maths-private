"""Audit check for IB/2017/P4/q20H (fresh auditor, Claude Opus 5.5)."""
from fractions import Fraction
from itertools import combinations
import networkx as nx

E = {('s','a'):8, ('s','c'):5, ('s','b'):9, ('a','d'):6, ('c','a'):4,
     ('c','d'):2, ('b','c'):7, ('c','e'):6, ('b','e'):5, ('e','d'):4,
     ('d','t'):11, ('e','t'):13}
inner = ['a','b','c','d','e']

def cuts(cap):
    out = []
    for r in range(len(inner)+1):
        for sub in combinations(inner, r):
            S = {'s', *sub}
            fwd = [(u,v) for (u,v) in E if u in S and v not in S]
            out.append((sum(cap[e] for e in fwd), sorted(S), len(fwd)))
    return sorted(out)

cs = cuts(E)
print("min cut capacity:", cs[0][0], "S =", cs[0][1], "#edges", cs[0][2])
print("cuts attaining min:", [c[1] for c in cs if c[0]==cs[0][0]])
print("second smallest cut capacity:", sorted({c[0] for c in cs})[1])

# augmenting paths used in the rework
paths = [(['s','a','d','t'],6), (['s','c','d','t'],2), (['s','c','e','t'],3),
         (['s','b','e','t'],5), (['s','b','c','e','t'],3)]
f = {e:0 for e in E}
for p,amt in paths:
    for u,v in zip(p,p[1:]):
        f[(u,v)] += amt
assert all(0 <= f[e] <= E[e] for e in E)
for n in inner:
    assert sum(f[e] for e in E if e[1]==n) == sum(f[e] for e in E if e[0]==n), n
val = sum(f[e] for e in E if e[0]=='s')
print("constructed flow:", {f"{u}{v}":f[(u,v)] for (u,v) in E}, "value", val)

# labelling from s in residual network
res = {}
for (u,v),c in E.items():
    res[(u,v)] = res.get((u,v),0) + c - f[(u,v)]
    res[(v,u)] = res.get((v,u),0) + f[(u,v)]
lab = {'s'}; stack=['s']
while stack:
    u = stack.pop()
    for (x,y),r in res.items():
        if x==u and r>0 and y not in lab:
            lab.add(y); stack.append(y)
print("labelled set after termination:", sorted(lab))

G = nx.DiGraph()
for (u,v),c in E.items(): G.add_edge(u,v,capacity=c)
print("networkx max flow:", nx.maximum_flow_value(G,'s','t'))

# (d): add eps to every capacity
for eps in [Fraction(1,10), Fraction(1,2), Fraction(1), Fraction(3)]:
    cap = {e:c+eps for e,c in E.items()}
    m = min(c[0] for c in cuts(cap))
    G2 = nx.DiGraph()
    for (u,v),c in cap.items(): G2.add_edge(u,v,capacity=float(c))
    print(f"eps={eps}: new max flow {m} (networkx {nx.maximum_flow_value(G2,'s','t'):.4f}), increase {m-19}")
# tiny counterexample: s->a->t, s->b->t all capacity 1
eps = Fraction(1,4)
print("two-path example: before 2, after", min(1+eps,1+eps)*2)
