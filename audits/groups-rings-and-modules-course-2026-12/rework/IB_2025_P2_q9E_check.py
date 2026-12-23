"""Auditor check: brute force parts (b),(c),(d) in quotients of Z, F_2[x], F_3[x], Z[i]."""
from itertools import product

def test(name, elems, mul, one, zero, primes_div, d_reduce):
    """elems of R/I; primes_div(x) = tuple of booleans p_i | x; d_reduce: R/I -> R/(d)."""
    units = {x for x in elems if any(mul(x, y) == one for y in elems)}
    assert units == {x for x in elems if not any(primes_div(x))}, name
    def nil(x):
        y = x
        for _ in range(12):
            if y == zero: return True
            y = mul(y, x)
        return y == zero
    assert {x for x in elems if nil(x)} == {x for x in elems if all(primes_div(x))}, name
    red = {d_reduce(x) for x in elems}
    mulD = lambda u, v: d_reduce(mul(u, v))
    uD = {u for u in red if any(mulD(u, v) == d_reduce(one) for v in red)}
    assert {d_reduce(x) for x in units} == uD, name
    print(f"{name}: |R/I|={len(elems)} units={len(units)} -> |(R/d)*|={len(uD)} surjective ok")

def integers(fac):
    N = d = 1
    for p, e in fac: N *= p**e; d *= p
    test(f"Z {fac}", range(N), lambda a, b: a*b % N, 1 % N, 0,
         lambda x: tuple(x % p == 0 for p, _ in fac), lambda x: x % d)
for fac in ([(2,1)], [(2,5)], [(3,3)], [(2,3),(3,2)], [(2,2),(3,1),(5,2)], [(2,1),(3,1),(7,2)]):
    integers(fac)

def polys(q, fac):
    def mulp(a, b):
        r = [0]*(len(a)+len(b)-1)
        for i, u in enumerate(a):
            for j, v in enumerate(b): r[i+j] = (r[i+j]+u*v) % q
        return r
    def mod(a, m):               # m monic, low degree first
        a = list(a); n = len(m)-1
        while len(a) > n:
            c = a.pop()
            for i in range(n): a[len(a)-n+i] = (a[len(a)-n+i]-c*m[i]) % q
        return tuple(a + [0]*(n-len(a)))
    N, d = [1], [1]
    for p, e in fac:
        d = mulp(d, p)
        for _ in range(e): N = mulp(N, p)
    n = len(N)-1
    test(f"F_{q}[x] {fac}", list(product(range(q), repeat=n)), lambda a, b: mod(mulp(a, b), N),
         mod([1], N), (0,)*n, lambda x: tuple(not any(mod(x, p)) for p, _ in fac),
         lambda x: mod(mod(x, d), N) if n >= len(d)-1 else mod(x, d))
polys(2, [([0,1],3)]); polys(2, [([0,1],2),([1,1],2)]); polys(2, [([1,1,1],2),([0,1],2)])
polys(3, [([0,1],2),([1,1],1)]); polys(3, [([1,0,1],1),([2,1],2)])

def gauss(fac):
    # Gaussian integers as integer pairs
    mul = lambda a, b: (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    N = d = (1, 0)
    for p, e in fac:
        d = mul(d, p)
        for _ in range(e): N = mul(N, p)
    def mod(a, m):
        nn = m[0]**2+m[1]**2
        t = mul(a, (m[0], -m[1])); q = (t[0]//nn, t[1]//nn); s = mul(q, m)
        return (a[0]-s[0], a[1]-s[1])
    R = N[0]**2+N[1]**2
    el = sorted({mod((a, b), N) for a in range(R) for b in range(R)})
    assert len(el) == R
    test(f"Z[i] {fac}", el, lambda a, b: mod(mul(a, b), N), mod((1,0), N), (0,0),
         lambda x: tuple(mod(x, p) == (0,0) for p, _ in fac), lambda x: mod(x, d))
gauss([((1,1),4)]); gauss([((1,1),3),((2,1),1)]); gauss([((2,1),1),((2,-1),2)]); gauss([((3,0),1),((1,1),2)])
