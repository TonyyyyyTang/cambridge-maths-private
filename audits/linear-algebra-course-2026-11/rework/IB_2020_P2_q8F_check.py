from itertools import product
def run(p):
    R = range(p)
    mats = list(product(R, repeat=4))
    mul = lambda a,b: ((a[0]*b[0]+a[1]*b[2])%p,(a[0]*b[1]+a[1]*b[3])%p,(a[2]*b[0]+a[3]*b[2])%p,(a[2]*b[1]+a[3]*b[3])%p)
    add = lambda a,b: tuple((x+y)%p for x,y in zip(a,b))
    sub = lambda a,b: tuple((x-y)%p for x,y in zip(a,b))
    vec = list(product(R, repeat=2))
    ap = lambda a,v: ((a[0]*v[0]+a[1]*v[1])%p,(a[2]*v[0]+a[3]*v[1])%p)
    I, Z = (1,0,0,1), (0,0,0,0)
    idem = [a for a in mats if mul(a,a)==a]
    # first part: a idempotent iff a is the identity on its image
    for a in mats:
        im = {ap(a,v) for v in vec}
        ker = {v for v in vec if ap(a,v)==(0,0)}
        fixes = all(ap(a,u)==u for u in im)
        assert fixes == (a in idem)
        if a in idem: assert im & ker == {(0,0)} and len(im)*len(ker)==p*p
    # (i), (ii)
    N = (0,1,0,0); assert mul(N,mul(N,N))==mul(N,N) and mul(N,N)!=N
    U = (1,1,0,1); d = sub(I,U); assert mul(U,mul(d,d))==Z and mul(U,U)!=U
    for a in idem: d=sub(I,a); assert mul(a,mul(d,d))==Z
    # (iii)
    bad = [(a,b) for a in idem for b in idem if mul(add(a,b),add(a,b))==add(a,b) and mul(a,b)!=Z]
    # (iv)
    a,b = (1,0,0,0),(0,0,1,1)
    assert a in idem and b in idem and mul(a,b)==Z and mul(b,a)!=Z and add(a,b) not in idem
    return bad, I
for p in (2,3,5):
    bad, I = run(p)
    print("p =", p, "counterexamples to (iii):", len(bad))
    assert (len(bad) > 0) == (p == 2)
    if p == 2: assert (I,I) in bad
print("PASS: exhaustive 2x2 check over F_2, F_3, F_5; (iii) fails only in characteristic 2")
