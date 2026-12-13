"""Audit check for IB/2015/P2/q9H (fresh auditor rework)."""
from fractions import Fraction as F
from itertools import combinations
import random
from scipy.optimize import linprog

# constraints a.x <= b
A = [((1, 4), 30), ((3, 7), 60), ((-1, 0), 0), ((0, -1), 0)]

def feas(x):
    return all(a[0]*x[0] + a[1]*x[1] <= b for a, b in A)

verts = []
for (a, b), (c, d) in combinations(A, 2):
    det = a[0]*c[1] - a[1]*c[0]
    if det == 0:
        continue
    x = (F(b*c[1] - a[1]*d, det), F(a[0]*d - b*c[0], det))
    print("pair", a, c, "->", x, "feasible" if feas(x) else "infeasible")
    if feas(x):
        verts.append(x)
verts = sorted(set(verts))
print("extreme points:", verts)
assert verts == [(0, 0), (0, F(15, 2)), (6, 6), (20, 0)]

def formula(c1, c2):
    if c2 <= F(7, 3)*c1:
        return 20*c1
    if c2 <= 4*c1:
        return 6*(c1 + c2)
    return F(15, 2)*c2

# exact: max over vertices equals formula
random.seed(1)
for _ in range(20000):
    c1 = F(random.randint(1, 500), random.randint(1, 50))
    c2 = F(random.randint(1, 500), random.randint(1, 50))
    assert max(c1*x + c2*y for x, y in verts) == formula(c1, c2)
for c1, c2 in [(3, 7), (1, 4), (3, 8), (1, 1), (1, 100)]:
    assert max(c1*x + c2*y for x, y in verts) == formula(F(c1), F(c2))
# dual certificate in middle region
for c1, c2 in [(3, 7), (1, 3), (1, 4), (2, 7)]:
    y1, y2 = F(3*c2 - 7*c1, 5), F(4*c1 - c2, 5)
    assert y1 >= 0 and y2 >= 0 and y1 + 3*y2 == c1 and 4*y1 + 7*y2 == c2
    assert 30*y1 + 60*y2 == 6*(c1 + c2)
# scipy cross-check
for _ in range(300):
    c1, c2 = random.uniform(0.01, 10), random.uniform(0.01, 10)
    r = linprog([-c1, -c2], A_ub=[[1, 4], [3, 7]], b_ub=[30, 60], bounds=[(0, None)]*2)
    assert abs(-r.fun - float(formula(F(c1), F(c2)))) < 1e-7
print("value formula verified (exact on 20000 rational samples + boundaries; scipy on 300)")
print("ALL CHECKS PASSED")
