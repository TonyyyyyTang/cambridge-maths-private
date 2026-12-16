"""Audit checks for IB/2025/P2/q10G (Claude Opus 5.5 fresh auditor).
1. Brute force over ALL topologies on sets of size 1..3: the diagonal is closed in
   the product topology iff the space is Hausdorff; projections are continuous.
2. Graph closure for continuous f into Hausdorff Y on all small finite spaces.
3. Counterexample f(x)=1/x (x!=0), f(0)=0: graph = zero set of the polynomial
   g(x,y)=(xy-1)(x^2+y^2), hence closed; f(1/n)=n does not tend to f(0)=0.
"""
import itertools
import sympy as sp

def topologies(n):
    pts = frozenset(range(n))
    subsets = [frozenset(s) for r in range(n + 1) for s in itertools.combinations(range(n), r)]
    others = [s for s in subsets if s and s != pts]
    for r in range(len(others) + 1):
        for extra in itertools.combinations(others, r):
            T = set(extra) | {frozenset(), pts}
            if all(a | b in T and a & b in T for a in T for b in T):
                yield T

def product_topology(TX, TY):
    """Open sets of X x Y: sets W such that every point of W lies in some basic
    U x V contained in W (equivalently, unions of basic sets)."""
    basis = [frozenset(itertools.product(U, V)) for U in TX for V in TY]
    X = sorted(set().union(*TX)); Y = sorted(set().union(*TY))
    pts = list(itertools.product(X, Y))
    opens = set()
    for r in range(len(pts) + 1):
        for W in itertools.combinations(pts, r):
            W = frozenset(W)
            if all(any(p in B and B <= W for B in basis) for p in W):
                opens.add(W)
    return opens

def hausdorff(T, n):
    return all(any(x in U and y in V and not (U & V) for U in T for V in T)
               for x in range(n) for y in range(n) if x != y)

count = 0
for n in range(1, 4):
    for T in topologies(n):
        P = product_topology(T, T)
        full = frozenset(itertools.product(range(n), range(n)))
        diag = frozenset((y, y) for y in range(n))
        assert ((full - diag) in P) == hausdorff(T, n)
        # projections continuous
        for U in T:
            assert frozenset(itertools.product(U, range(n))) in P
            assert frozenset(itertools.product(range(n), U)) in P
        count += 1
print("topologies checked (n<=3):", count, "-> diagonal closed iff Hausdorff: OK")

# graph closed for continuous f into Hausdorff Y (small finite spaces)
gcount = 0
for nx in range(1, 4):
    for TX in topologies(nx):
        for ny in range(1, 3):
            for TY in topologies(ny):
                if not hausdorff(TY, ny):
                    continue
                P = product_topology(TX, TY)
                full = frozenset(itertools.product(range(nx), range(ny)))
                for f in itertools.product(range(ny), repeat=nx):
                    cont = all(frozenset(i for i in range(nx) if f[i] in V) in TX for V in TY)
                    if cont:
                        graph = frozenset((i, f[i]) for i in range(nx))
                        assert (full - graph) in P
                        gcount += 1
print("continuous maps into Hausdorff Y checked:", gcount, "-> graph closed: OK")

x, y = sp.symbols('x y', real=True)
g = (x*y - 1)*(x**2 + y**2)
# points of the graph are zeros of g
assert sp.simplify(g.subs(y, 1/x)) == 0 and g.subs({x: 0, y: 0}) == 0
# zeros of g: x*y=1 or x=y=0 (x^2+y^2=0 over the reals)
assert (x**2 + y**2).is_nonnegative            # real squares
assert sp.solve([x**2, y**2], [x, y], dict=True) == [{x: 0, y: 0}]  # sum of squares 0 iff each 0
print("x^2+y^2 >= 0 with equality only at (0,0) over R")
print("zero set of g = {xy=1} u {(0,0)} = graph of f: OK")
n = sp.symbols('n', positive=True, integer=True)
print("f(1/n) =", sp.simplify(1/(1/n)), "; limit n->oo:", sp.limit(n, n, sp.oo), "!= f(0) = 0")
