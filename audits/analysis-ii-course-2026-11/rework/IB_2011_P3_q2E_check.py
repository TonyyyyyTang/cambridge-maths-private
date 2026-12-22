import sympy as sp
n, x, y, M = sp.symbols('n x y M', positive=True)
# f(x)=x^2 on R: points n and n+1/n
gap = sp.simplify((n+1/n) - n); img = sp.expand((n+1/n)**2 - n**2)
assert gap == 1/n and sp.limit(gap, n, sp.oo) == 0
assert sp.simplify(img - (2 + 1/n**2)) == 0
for k in range(1, 2000):
    assert img.subs(n, k) > 2 if k < 50 else 2 + sp.Rational(1, k*k) > 2
# x^2-y^2=(x-y)(x+y), so |f(x)-f(y)| <= 2M|x-y| on [-M,M]
assert sp.expand((x-y)*(x+y) - (x**2-y**2)) == 0
import random
random.seed(2)
for _ in range(20000):
    m = random.uniform(0.1, 50); a, b = random.uniform(-m, m), random.uniform(-m, m)
    assert abs(a*a-b*b) <= 2*m*abs(a-b) + 1e-9
# a Cauchy sequence (partial sums of 1/k!) has Cauchy image, with the explicit bound
s, S = sp.Integer(0), []
for k in range(25):
    s += sp.Rational(1, sp.factorial(k)); S.append(s)
for i in range(10, 25):
    for j in range(10, 25):
        assert abs(S[i]**2-S[j]**2) <= 6*abs(S[i]-S[j]) < sp.Rational(1, 10**6)
print("PASS x^2: |x-y|=1/n but |f(x)-f(y)|=2+1/n^2>2; Lipschitz 2M on [-M,M]")
