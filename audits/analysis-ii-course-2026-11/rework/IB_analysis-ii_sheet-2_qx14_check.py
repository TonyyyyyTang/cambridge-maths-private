from fractions import Fraction

def d(a, b):
    if a == b: return Fraction(0)
    m, k = abs(a-b), 0
    while m % 7 == 0: m //= 7; k += 1
    return Fraction(1, 7**k)

for n in range(200):
    assert d(7**n, 0) == Fraction(1, 7**n)
for N in range(1, 40):                       # eps = 7^-N: all n > N work
    assert all(d(7**n, 0) < Fraction(1, 7**N) for n in range(N+1, N+40))
R = range(-30, 31)
assert all(d(a, c) <= max(d(a, b), d(b, c)) for a in R for b in R for c in R)
print("PASS: d(7^n,0) = 7^-n for n < 200 and the tail estimate holds")
