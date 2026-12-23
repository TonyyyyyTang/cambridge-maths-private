"""Z[sqrt(-5)] norm facts, and the integral-domain test for Z/nZ."""
from sympy import isprime
R = range(-10, 11)
def mul(x, y): return (x[0]*y[0] - 5*x[1]*y[1], x[0]*y[1] + x[1]*y[0])
def N(x): return x[0]**2 + 5*x[1]**2
E = [(a, b) for a in R for b in R]
assert mul((1, 1), (1, -1)) == (6, 0) == mul((2, 0), (3, 0))
print("norms of 2, 3, 1+s, 1-s:", [N(x) for x in [(2,0),(3,0),(1,1),(1,-1)]])
print("elements of norm 1:", [x for x in E if N(x) == 1])
print("elements of norm 2 or 3:", [x for x in E if N(x) in (2, 3)])
# 2 divides a+bs iff a, b both even
assert (1 % 2, 1 % 2) != (0, 0)
def domain(n):
    n = abs(n)
    if n == 1: return False                       # zero ring
    return all(a*b % n for a in range(1, n) for b in range(1, n))
for n in range(-120, 121):
    if n == 0: continue                           # Z/0Z = Z, handled by hand
    assert domain(n) == isprime(abs(n)), n
print("nonzero |n| <= 120: domain iff |n| prime: ok")
