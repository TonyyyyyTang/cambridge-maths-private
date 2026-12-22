"""Blind audit check, IB/2014/P3/q14F: exhaustive over small planar graphs + symbolic identity."""
from collections import Counter
import networkx as nx, sympy as sp
from networkx.generators.atlas import graph_atlas_g

# symbolic: 6F-2E with F=2-V+E equals 12-6V+4E = 12+sum(2m-6)V_m, using sum mV_m=2E, sum V_m=V
v = sp.symbols('v3:10'); V = sum(v); E = sp.Rational(1, 2)*sum(m*v[m-3] for m in range(3, 10))
F = 2 - V + E
assert sp.expand(6*F - 2*E - 12 - sum((2*m-6)*v[m-3] for m in range(3, 10))) == 0
print("identity 6F-2E = 12+sum(2m-6)V_m: ok")

def data(G):
    ok, emb = nx.check_planarity(G)
    if not ok: return None
    seen, Fn = set(), Counter()
    for a, b in emb.edges():
        if (a, b) not in seen:
            Fn[len(emb.traverse_face(a, b, mark_half_edges=seen))] += 1
    return Fn, Counter(d for _, d in G.degree())

def test(G):
    r = data(G)
    if r is None: return None
    Fn, Vm = r
    V, E, F = G.number_of_nodes(), G.number_of_edges(), sum(Fn.values())
    assert V-E+F == 2 and 2*E == sum(n*k for n, k in Fn.items()) >= 3*F
    if min(Vm) < 3: return None
    assert Vm[3] + Fn[3] > 0
    assert 6*F-2*E == 12+sum((2*m-6)*k for m, k in Vm.items())
    small = Fn[3]+Fn[4]+Fn[5]
    assert small >= 4
    return small, Vm[3], Fn[3]

n, mins = 0, Counter()
for G in graph_atlas_g():
    if G.number_of_nodes() >= 4 and nx.is_biconnected(G):   # faces are bounded by simple cycles
        r = test(G)
        if r: n += 1; mins[r[0]] += 1
print("2-connected planar simple graphs, <=7 vertices, min degree>=3:", n, "; small-face counts:", dict(sorted(mins.items())))
for name, G in [("tetrahedron", nx.tetrahedral_graph()), ("cube", nx.cubical_graph()), ("octahedron", nx.octahedral_graph()),
                ("dodecahedron", nx.dodecahedral_graph()), ("icosahedron", nx.icosahedral_graph()), ("truncated tetrahedron", nx.truncated_tetrahedron_graph())]:
    print(f"{name}: (F3+F4+F5, V3, F3) = {test(G)}")
print("ALL PASS")
