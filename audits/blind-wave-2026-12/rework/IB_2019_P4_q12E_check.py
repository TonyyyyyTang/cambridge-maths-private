import sympy as sp
t=sp.symbols('t')
def d(f,g): return min(sp.integrate(sp.Abs(f-g),(t,0,1)),1)
c=[sp.Integer(k) for k in range(8)]
assert all(d(c[i],c[j])==1 for i in range(8) for j in range(i)); print('constants 0..7: pairwise distance exactly 1')
# ramps: 0 up to 1/2, 1 from 1/2+1/n
def ramp(n): return lambda s: min(max(n*(s-sp.Rational(1,2)),0),1)
def L1(m,n):  # exact integral of piecewise-linear difference, m<n
    pts=[sp.Rational(1,2),sp.Rational(1,2)+sp.Rational(1,n),sp.Rational(1,2)+sp.Rational(1,m)]
    v=[abs(ramp(n)(p)-ramp(m)(p)) for p in pts]
    return sum((pts[i+1]-pts[i])*(v[i]+v[i+1])/2 for i in range(2))
for m in range(2,12):
    for n in range(m+1,14):
        assert L1(m,n)==sp.Rational(1,2)*(sp.Rational(1,m)-sp.Rational(1,n))
print('ramps: distance = (1/m-1/n)/2, so Cauchy')
