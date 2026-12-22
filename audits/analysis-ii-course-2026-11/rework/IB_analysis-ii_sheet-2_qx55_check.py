"""Blind audit check: IB/analysis-ii/sheet-2/qx55.
Exact model of the subsets of R determined by breakpoints p_1<...<p_m: a flag for
each p_j and, on each of the m+1 open gaps, a type: 0 empty, 1 full, 2 rationals,
3 irrationals (types 2, 3 are dense with empty interior)."""
from itertools import product
def cl(E):
    p, g = E
    return (tuple(int(p[j] or g[j] != 0 or g[j+1] != 0) for j in range(len(p))),
            tuple(int(t != 0) for t in g))
def it(E):
    p, g = E
    return (tuple(int(p[j] and g[j] == 1 and g[j+1] == 1) for j in range(len(p))),
            tuple(int(t == 1) for t in g))
def comp(E):
    p, g = E
    return tuple(1 - v for v in p), tuple({0: 1, 1: 0, 2: 3, 3: 2}[t] for t in g)
def orbit(E):
    S, todo = {E}, [E]
    while todo:
        A = todo.pop()
        for B in (cl(A), it(A)):
            if B not in S: S.add(B); todo.append(B)
    return S
best = count = 0
for m in range(0, 5):
    for p in product((0, 1), repeat=m):
        for g in product(range(4), repeat=m+1):
            E = (p, g); count += 1
            assert cl(comp(E)) == comp(it(E))                       # (iii)
            assert cl(it(cl(it(E)))) == cl(it(E))                   # (iv)
            assert it(cl(it(cl(E)))) == it(cl(E))
            k = len(orbit(E)); best = max(best, k); assert k <= 7
assert best == 7
# (v) E = (0,1) u (1,2) u {3} u (Q n [4,5]); breakpoints 0,1,2,3,4,5
E = ((0, 0, 0, 1, 1, 1), (0, 1, 1, 0, 0, 2, 0))
sets = {'E': E, 'cl': cl(E), 'int cl': it(cl(E)), 'cl int cl': cl(it(cl(E))),
        'int': it(E), 'cl int': cl(it(E)), 'int cl int': it(cl(it(E)))}
expect = {'cl': ((1,1,1,1,1,1), (0,1,1,0,0,1,0)),        # [0,2] u {3} u [4,5]
 'int cl': ((0,1,0,0,0,0), (0,1,1,0,0,1,0)),             # (0,2) u (4,5)
 'cl int cl': ((1,1,1,0,1,1), (0,1,1,0,0,1,0)),          # [0,2] u [4,5]
 'int': ((0,0,0,0,0,0), (0,1,1,0,0,0,0)),                # (0,1) u (1,2)
 'cl int': ((1,1,1,0,0,0), (0,1,1,0,0,0,0)),             # [0,2]
 'int cl int': ((0,1,0,0,0,0), (0,1,1,0,0,0,0))}         # (0,2)
for k, v in expect.items(): assert sets[k] == v, k
assert len(set(sets.values())) == 7 and orbit(E) == set(sets.values())
print(f"PASS: {count} model sets satisfy (iii), the length-4 reductions and orbit <= 7; the example gives exactly 7")
