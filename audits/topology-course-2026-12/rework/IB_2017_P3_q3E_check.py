"""Blind audit check for IB/2017/P3/q3E (Claude Opus 5.5 fresh auditor).

Brute force over every topology on sets of size 1, 2, 3 (X x X has <= 9 points):
  * unions of basic boxes U x V form a topology (contain whole space, closed under
    pairwise intersection), and agree with "S open iff each point of S lies in a
    box inside S";
  * the projections p, q are continuous for the product topology;
  * X is Hausdorff  <=>  Delta is closed in X x X.
"""
from itertools import combinations, product


def powerset(s):
    s = list(s)
    for r in range(len(s) + 1):
        for c in combinations(s, r):
            yield frozenset(c)


def all_topologies(n):
    pts = frozenset(range(n))
    subsets = [S for S in powerset(pts) if S and S != pts]
    res = []
    for r in range(len(subsets) + 1):
        for extra in combinations(subsets, r):
            T = set(extra) | {frozenset(), pts}
            if all(a | b in T and a & b in T for a in T for b in T):
                res.append(frozenset(T))
    return res


def union_closure(basis):
    opens = {frozenset()} | set(basis)
    changed = True
    while changed:
        changed = False
        cur = list(opens)
        for a in cur:
            for b in cur:
                c = a | b
                if c not in opens:
                    opens.add(c)
                    changed = True
    return opens


def hausdorff(T, X):
    return all(any(x in U and y in V and not (U & V) for U in T for V in T)
               for x in X for y in X if x != y)


counts, basis_fail, proj_fail, mismatch, defn_fail = {}, 0, 0, 0, 0
for n in (1, 2, 3):
    X = frozenset(range(n))
    XX = frozenset(product(X, X))
    tops = all_topologies(n)
    counts[n] = len(tops)
    for T in tops:
        basis = {frozenset(product(U, V)) for U in T for V in T}
        PT = union_closure(basis)
        PT2 = {S for S in powerset(XX)
               if all(any(pt in B and B <= S for B in basis) for pt in S)}
        if PT != PT2:
            defn_fail += 1
        if XX not in PT or not all(a & b in PT for a in PT for b in PT):
            basis_fail += 1
        for U in T:
            if frozenset(product(U, X)) not in PT or frozenset(product(X, U)) not in PT:
                proj_fail += 1
        diag = frozenset((x, x) for x in X)
        if ((XX - diag) in PT) != hausdorff(T, X):
            mismatch += 1

print("number of topologies on 1,2,3 points:", counts)
print("two descriptions of product topology disagree:", defn_fail)
print("product-basis topology axiom failures:", basis_fail)
print("projection continuity failures:", proj_fail)
print("Hausdorff <=> Delta closed mismatches:", mismatch)
assert counts == {1: 1, 2: 4, 3: 29}
assert defn_fail == basis_fail == proj_fail == mismatch == 0
print("ALL CHECKS PASSED")
