"""Blind-audit check: action of (z-1)/(z+1) and (z-i)/(z+i) on the 8 regions."""
import random
from fractions import Fraction as F
import sympy as sp

x, y = sp.symbols('x y', real=True)
z = x + sp.I*y
r2 = x**2 + y**2
# exact identities: (z-a)*conj(z+a) = expected numerator
assert sp.expand((z-1)*(x+1-sp.I*y) - (r2-1+2*sp.I*y)) == 0
assert sp.expand((z-sp.I)*(x-sp.I*(y+1)) - (r2-1-2*sp.I*x)) == 0
assert sp.expand(((x+1)**2+y**2) - ((x-1)**2+y**2) - 4*x) == 0
assert sp.expand((x**2+(y+1)**2) - (x**2+(y-1)**2) - 4*y) == 0
print("identities ok")

def region(a, b):
    """1-4: quadrants inside unit circle; 5-8: quadrants outside; None on a boundary."""
    if a == 0 or b == 0 or a*a+b*b == 1:
        return None
    q = {(1, 1): 1, (0, 1): 2, (0, 0): 3, (1, 0): 4}[(int(a > 0), int(b > 0))]
    return q + (4 if a*a+b*b > 1 else 0)

def div(a, b, c, d):
    n = c*c+d*d
    return (a*c+b*d)/n, (b*c-a*d)/n

random.seed(9)
maps = {'f=(z-1)/(z+1)': lambda a, b: div(a-1, b, a+1, b),
        'g=(z-i)/(z+i)': lambda a, b: div(a, b-1, a, b+1)}
for name, m in maps.items():
    img = {k: set() for k in range(1, 9)}
    cnt = 0
    for _ in range(40000):
        s = random.choice([1, 1, 5])
        a, b = (F(random.randint(-997, 997), 500)*s for _ in range(2))
        k = region(a, b)
        if k is None:
            continue
        img[k].add(region(*m(a, b)))
        cnt += 1
    assert all(len(v) == 1 and None not in v for v in img.values())
    p = {k: next(iter(v)) for k, v in img.items()}
    assert sorted(p.values()) == list(range(1, 9))
    seen, cyc = set(), []
    for k in p:
        c = []
        while k not in seen:
            seen.add(k); c.append(k); k = p[k]
        if c:
            cyc.append(tuple(c))
    print(name, 'exact samples', cnt, 'permutation', p, 'cycles', cyc)
    want = [(1, 2, 6, 5), (3, 7, 8, 4)] if name[0] == 'f' else [(1, 3, 6), (2,), (4, 7, 5), (8,)]
    assert cyc == want
print("all ok")
