"""Audit check for sheet-2 qx14: I = oint P'/P dz."""
import cmath, math, random
import sympy as sp

def I(coeffs, centre, R, N=20000):
    # coeffs: highest degree first; trapezium rule on an anticlockwise circle
    d = [c*(len(coeffs)-1-k) for k, c in enumerate(coeffs[:-1])]
    def ev(c, z):
        s = 0
        for a in c: s = s*z + a
        return s
    t = 0
    for k in range(N):
        e = cmath.exp(2j*math.pi*k/N)
        z = centre + R*e
        t += ev(d, z)/ev(coeffs, z)*1j*R*e
    return t*2*math.pi/N

random.seed(5)
z = sp.symbols('z')
for n in range(1, 7):
    c = [complex(random.uniform(-2, 2), random.uniform(-2, 2)) for _ in range(n+1)]
    A = sum(abs(c[n-j]*(j-n)) for j in range(n))  # sum |(j-n) a_j|
    R0 = max(1, 2*sum(abs(x) for x in c[1:])/abs(c[0]))
    for R in (1.01*R0, 10*R0, 100*R0):
        v = I(c, 0, R)
        bound = 4*math.pi*A/(abs(c[0])*R)
        assert abs(v - 2j*math.pi*n) < 1e-8 and abs(v-2j*math.pi*n) <= bound + 1e-8
    print(n, "R>=R0: I/(2 pi i) =", complex(round((v/(2j*math.pi)).real, 9), round((v/(2j*math.pi)).imag, 9)))
# contour enclosing no zeros: P = z^3-1 (roots of modulus 1), circles missing the roots
for cen, r in ((0, .9), (3, 1.5), (-2+1j, .7)):
    v = I([1, 0, 0, -1], cen, r); assert abs(v) < 1e-9; print("no zeros enclosed", cen, r, abs(v) < 1e-9)
# symbolic: z P' - n P has degree <= n-1
for n in range(1, 7):
    a = sp.symbols('a0:%d' % (n+1)); P = sum(a[j]*z**j for j in range(n+1))
    Q = sp.Poly(sp.expand(z*sp.diff(P, z) - n*P), z)
    assert Q.degree() <= n-1 and sp.expand(Q.as_expr() - sum((j-n)*a[j]*z**j for j in range(n))) == 0
print("zP'-nP = sum_{j<n}(j-n)a_j z^j: ok")
