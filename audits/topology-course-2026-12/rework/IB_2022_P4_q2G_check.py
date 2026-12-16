"""Audit checks for IB/2022/P4/q2G: brute force over all topologies on small finite sets.
Theorem: Y Hausdorff, Z dense in X, f,g continuous, f|Z = g|Z  =>  f = g.
Also find counterexamples when Y is not Hausdorff."""
from itertools import product, combinations

def subsets(s):
    s = list(s)
    return [frozenset(c) for r in range(len(s) + 1) for c in combinations(s, r)]

def topologies(pts):
    pts = frozenset(pts)
    cand = [S for S in subsets(pts) if S and S != pts]
    out = []
    for r in range(len(cand) + 1):
        for extra in combinations(cand, r):
            T = set(extra) | {frozenset(), pts}
            if all(a | b in T and a & b in T for a in T for b in T):
                out.append(frozenset(T))
    return out

def closure(Z, T, pts):
    return frozenset(x for x in pts if all(U & Z for U in T if x in U))

def hausdorff(T, pts):
    return all(any(a in U and b in V and not (U & V) for U in T for V in T)
               for a in pts for b in pts if a != b)

def continuous(f, TX, TY, X):
    return all(frozenset(x for x in X if f[x] in V) in TX for V in TY)

X = (0, 1, 2)
results = {"hausdorff_cases": 0, "hausdorff_failures": 0, "nonhausdorff_counterexamples": 0}
example = None
for Yn in (2, 3):
    Y = tuple(range(Yn))
    TYs = topologies(Y)
    TXs = topologies(X)
    maps = [dict(zip(X, v)) for v in product(Y, repeat=len(X))]
    for TY in TYs:
        H = hausdorff(TY, Y)
        for TX in TXs:
            cont = [f for f in maps if continuous(f, TX, TY, X)]
            for Z in subsets(X):
                if closure(Z, TX, X) != frozenset(X):
                    continue
                for i, f in enumerate(cont):
                    for g in cont[i + 1:]:
                        if H:
                            results["hausdorff_cases"] += 1  # (TX, Z dense, TY Hausdorff, f != g) instances tested
                        if all(f[z] == g[z] for z in Z):
                            if H:
                                if f != g:
                                    results["hausdorff_failures"] += 1
                            elif f != g:
                                results["nonhausdorff_counterexamples"] += 1
                                if example is None:
                                    example = (sorted(map(sorted, TX)), sorted(Z), sorted(map(sorted, TY)), f, g)
print(results)
print("first non-Hausdorff counterexample (TX, Z, TY, f, g):", example)
assert results["hausdorff_failures"] == 0 and results["nonhausdorff_counterexamples"] > 0

# T1 is not enough: Y = R cofinite, f = id, g(x) = x on Q, x+1 off Q. Fibres of g are singletons:
# check on a sample of algebraic numbers using sympy rationality.
import sympy as sp
pts = [sp.Rational(1, 2), sp.sqrt(2), sp.sqrt(2) + 1, sp.Integer(3), sp.pi, sp.pi - 1]
g = lambda x: x if x.is_rational else x + 1
vals = [sp.nsimplify(g(p)) for p in pts]
print("g on sample:", vals)
for i in range(len(pts)):
    for j in range(len(pts)):
        if i != j:
            assert sp.simplify(g(pts[i]) - g(pts[j])) != 0  # injective on sample
print("ALL CHECKS PASSED")
