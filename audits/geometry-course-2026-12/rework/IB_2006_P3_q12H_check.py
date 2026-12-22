"""Blind audit check, IB/2006/P3/q12H: stereographic projection, antipodes, circles, great circles."""
import sympy as sp, random
u, v, p, q, k = sp.symbols('u v p q k', real=True)
D = u**2 + v**2 + 1
X = sp.Matrix([2*u/D, 2*v/D, (u**2 + v**2 - 1)/D])
assert sp.simplify(X.dot(X) - 1) == 0
assert sp.simplify(X[0]/(1-X[2]) - u) == 0 and sp.simplify(X[1]/(1-X[2]) - v) == 0
print("inverse formula lands on S^2 and inverts the projection: ok")
z = u + sp.I*v
A = -X
assert sp.simplify((A[0] + sp.I*A[1])/(1 - A[2]) + 1/(u - sp.I*v)) == 0
print("antipode of z is -1/conj(z): ok")
plane = -2*p*X[0] - 2*q*X[1] + (1-k)*X[2] + (1+k)
assert sp.simplify(plane*D/2 - (u**2+v**2 - 2*p*u - 2*q*v + k)) == 0
print("circle |z|^2-2Re(cbar z)+k=0 <-> plane -2px-2qy+(1-k)t+(1+k)=0: ok")
assert sp.expand((1-k)*1 + (1+k)) == 2
print("plane value at N is 2, so N is excluded: ok")
# exact check: great iff the unit-circle intersection is an antipodal pair
random.seed(3); F = sp.Rational; great = 0; cnt = 0
cases = [(F(random.randint(-6,6),random.randint(1,4)), F(random.randint(-6,6),random.randint(1,4)), F(random.randint(1,30),4)) for _ in range(150)]
cases += [(a, b, 1+a*a+b*b) for a in map(F, range(-2,3)) for b in map(F, range(-2,3)) if (a, b) != (0, 0)]
cases += [(F(0),F(0),F(4)), (F(2),F(0),F(1)), (F(3,2),F(0),F(1,4)), (F(5),F(0),F(1))]
for a, b, r2 in cases:
    K = a*a + b*b - r2
    if a == b == 0 and r2 == 1: continue
    is_great = (1 + K == 0)
    n2 = a*a + b*b
    # unit circle meets C on line 2(a x + b y) = 1+K : foot h=(1+K)/(2n2)*(a,b), half chord^2 = 1-|h|^2
    if n2 == 0: antip = False
    else:
        h = ((1+K)/(2*n2)*a, (1+K)/(2*n2)*b); half2 = 1 - h[0]**2 - h[1]**2
        antip = half2 > 0 and h == (0, 0)      # two points h +- s, negatives iff h = 0
    assert is_great == antip; cnt += 1; great += is_great
print(f"great <=> antipodal pair on the unit circle: {cnt} exact cases, {great} great: ok")
print("ALL OK")
