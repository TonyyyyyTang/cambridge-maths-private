from mpmath import mp, quad, quadosc, sin, cos, sinh, cosh, exp, pi, inf, mpf, si
mp.dps = 20
for a, k in [(1.3, .7), (.4, 2.1)]:
    n = 2*quad(lambda x: exp(-a*x)*cos(k*x), [0, 5, 20, 60, 150])
    assert abs(n-2*a/(a*a+k*k)) < 1e-10
def F(x, a, b):
    if x > b: return pi*sinh(a*b)*exp(-a*x)/a**2
    if x < -b: return pi*sinh(a*b)*exp(a*x)/a**2
    return pi/a**2*(1-exp(-a*b)*cosh(a*x))
def I(x, a, b):  # sin(bk)cos(kx) = [sin((b+x)k)+sin((b-x)k)]/2, imaginary part odd
    def J(s):
        if s == 0: return mpf(0)
        sg = 1 if s > 0 else -1; s = abs(s)
        f = lambda k: sin(s*k)/(k*(a*a+k*k)) if k else s/a**2
        return sg*(quad(f, [0, pi/s]) + quadosc(f, [pi/s, inf], omega=s))
    return J(b+x)+J(b-x)
for a, b in [(mpf('1.3'), mpf('0.8')), (mpf('.5'), mpf(2))]:
    for x in [-3, -b, -mpf('.6'), 0, mpf('.35'), b, mpf('2.7')]:
        d = abs(I(x, a, b)-F(x, a, b)); assert d < 1e-10, (a, b, x, d)
print("transform (i) and the k-integral agree with the formulae in x<-b, x=-b, |x|<b, x=b, x>b")
