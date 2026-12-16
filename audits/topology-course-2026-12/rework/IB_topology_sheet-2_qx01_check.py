"""Audit check for IB/topology/sheet-2/qx01 (blind rework, Claude Opus 5.5 auditor).
There is no numerical answer; this script exercises the set algebra used in the proof on a
concrete model: X = R (uncountable), subsets represented as ('fin', S) = S or ('cofin', S) = R \\ S
with S a finite set of rationals.  Finite sets are countable, so open sets of this form
(empty, or cofinite) are open in the co-countable topology; the checks verify
 1. arbitrary (finite families here) unions and finite intersections of such opens stay open;
 2. any two nonempty opens meet (the non-Hausdorff / constancy argument);
 3. for random sequences x_1..x_N (with a tail), U = X \\ {x_n : x_n != x} is an open
    neighbourhood of x missing every term different from x (the eventually-constant argument).
It supplements, and does not replace, the written proof."""
from fractions import Fraction as F
import random
random.seed(20261216)

def is_open(A):  # empty or cofinite (complement finite, hence countable)
    k, S = A
    return (k == 'fin' and not S) or k == 'cofin'

def union(A, B):
    (ka, Sa), (kb, Sb) = A, B
    if ka == 'fin' and kb == 'fin': return ('fin', Sa | Sb)
    if ka == 'cofin' and kb == 'cofin': return ('cofin', Sa & Sb)
    if ka == 'fin': Sa, Sb = Sb, Sa  # now A cofin, B fin
    return ('cofin', Sa - Sb)

def inter(A, B):
    (ka, Sa), (kb, Sb) = A, B
    if ka == 'fin' and kb == 'fin': return ('fin', Sa & Sb)
    if ka == 'cofin' and kb == 'cofin': return ('cofin', Sa | Sb)
    if ka == 'fin': return ('fin', Sa - Sb)
    return ('fin', Sb - Sa)

def nonempty(A):
    k, S = A
    return k == 'cofin' or bool(S)

def member(x, A):
    k, S = A
    return (x in S) if k == 'fin' else (x not in S)

def rand_open():
    if random.random() < 0.2: return ('fin', frozenset())
    return ('cofin', frozenset(F(random.randint(-30, 30), random.randint(1, 4)) for _ in range(random.randint(0, 8))))

for _ in range(5000):
    fam = [rand_open() for _ in range(random.randint(1, 6))]
    U = fam[0]; I = fam[0]
    for A in fam[1:]:
        U = union(U, A); I = inter(I, A)
    assert is_open(U) and is_open(I)
print("unions / finite intersections of opens stay open: ok (5000 random families)")

for _ in range(5000):
    A, B = rand_open(), rand_open()
    if nonempty(A) and nonempty(B):
        assert nonempty(inter(A, B))
print("any two nonempty opens intersect: ok")

for _ in range(2000):
    x = F(random.randint(-5, 5))
    seq = [F(random.randint(-5, 5)) for _ in range(random.randint(1, 30))]
    C = frozenset(t for t in seq if t != x)
    U = ('cofin', C)
    assert is_open(U) and member(x, U)
    assert all(member(t, U) == (t == x) for t in seq)
print("U = X minus {x_n != x} is an open nbhd of x containing exactly the terms equal to x: ok")
