"""Finite-ring sanity checks for IB/2017/P2/q11E (all finite rings are Noetherian). Supplements the proof."""
from itertools import product, combinations

def ring_zm(ms):
    els = list(product(*[range(m) for m in ms]))
    add = lambda a, b: tuple((x+y) % m for x, y, m in zip(a, b, ms))
    mul = lambda a, b: tuple((x*y) % m for x, y, m in zip(a, b, ms))
    return els, add, mul, tuple(0 for _ in ms), tuple(1 % m for m in ms)

def ring_poly(p):
    # F_p[x,y]/(x^2,xy,y^2): elements a+bx+cy
    els = list(product(range(p), repeat=3))
    add = lambda a, b: tuple((s+t) % p for s, t in zip(a, b))
    mul = lambda a, b: (a[0]*b[0] % p, (a[0]*b[1]+a[1]*b[0]) % p, (a[0]*b[2]+a[2]*b[0]) % p)
    return els, add, mul, (0, 0, 0), (1, 0, 0)

def analyse(name, R):
    els, add, mul, zero, one = R
    # all ideals: close up sums of principal ideals
    ideals = {frozenset(mul(r, a) for r in els) for a in els}
    while True:
        new = {frozenset(add(a, b) for a in I for b in J) for I in ideals for J in ideals} - ideals
        if not new: break
        ideals |= new
    full = frozenset(els)
    primes = [P for P in ideals if P != full and
              all(mul(a, b) not in P for a in els if a not in P for b in els if b not in P)]
    nil = set()
    for r in els:
        x = r
        for _ in range(len(els)+1):
            if x == zero: nil.add(r); break
            x = mul(x, r)
    assert frozenset(nil) in ideals                        # (a)
    inter = set(els)
    for P in primes: inter &= P
    assert inter == nil                                    # (c)
    # (b): S = multiplicative closure of 1 or 2 elements (no 1 thrown in)
    n = 0
    seen = set()
    for gens in [(a,) for a in els] + list(combinations(els, 2)):
        S = set(gens)
        while True:
            more = {mul(a, b) for a in S for b in S} - S
            if not more: break
            S |= more
        S = frozenset(S)
        if S in seen: continue
        seen.add(S)
        for I in ideals:
            if I & S: continue
            cand = [J for J in ideals if I <= J and not J & S]
            maxi = [J for J in cand if not any(J < K for K in cand)]
            assert maxi and all(J in primes for J in maxi) # every maximal member is prime
            n += 1
    print(f"{name}: ideals {len(ideals)}, primes {len(primes)}, |N| {len(nil)}, (S,I) pairs {n}: ok")

analyse("zero ring", ring_zm([1]))
for m in (4, 6, 8, 12, 30, 36): analyse(f"Z/{m}", ring_zm([m]))
for ms in ([2, 2, 2], [4, 3], [4, 2], [4, 4]): analyse(f"Z/{ms}", ring_zm(ms))
analyse("F2[x,y]/(x,y)^2", ring_poly(2)); analyse("F3[x,y]/(x,y)^2", ring_poly(3))
print("all passed")
