import sympy as sp, random
from mpmath import mp, mpf, sqrt, log
x,y,s=sp.symbols('x y s',positive=True)   # s = sqrt(a)
g=lambda t:(t+s**2/t)/2
assert sp.simplify(g(x)-s-(x-s)**2/(2*x))==0
assert sp.simplify(g(x)-g(y)-(x-y)*(1-s**2/(x*y))/2)==0
# one-step error ratio e/(2(s+e)) equals 1/10 exactly at e=s/4
e=sp.symbols('e',positive=True)
assert sp.solve(sp.Eq(e/(2*(s+e)),sp.Rational(1,10)),e)==[s/4]
assert sp.limit((g(x)-g(y))/(x-y),y,sp.oo)==sp.Rational(1,2)  # constant 1/2 is the best on [s,oo)
mp.dps=400
random.seed(1)
for _ in range(300):
    a=mpf(10)**random.uniform(-6,6); r=sqrt(a); t=mpf(10)**random.uniform(-6,6)
    t=(t+a/t)/2; assert t>=r
    e0=t-r
    for n in range(1,60):
        u=(t+a/t)/2
        assert u>=r*(1-mpf(10)**-390)
        err=t-r; new=u-r
        if err>r*mpf(10)**-100:   # below this, 400-digit cancellation error swamps the relative gap err/r
            assert new<=err/2 and new<=err**2/(2*r)
            if err<=r/4: assert new<=err/10
            assert new<=e0/mpf(2)**n
        t=u
    assert abs(t-r)<r*mpf(10)**-300
# the same inequalities in exact rational arithmetic (a=s^2, s rational), no rounding
from fractions import Fraction as F
for _ in range(300):
    q=F(random.randint(1,10**6),random.randint(1,10**6)); er=q*F(random.randint(1,10**6),10**random.randint(1,200))
    X=q+er; nw=(X+q*q/X)/2-q
    assert nw==er**2/(2*X) and nw<=er/2 and nw<=er**2/(2*q) and (er>q/4 or nw<=er/10)
assert 2**3<10<=2**4 and 3<log(10)/log(2)<4
print("PASS square-root iteration: identities, invariance, contraction 1/2, one-step digit gain for e<=sqrt(a)/4")
