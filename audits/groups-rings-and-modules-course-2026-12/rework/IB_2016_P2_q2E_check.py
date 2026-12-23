"""Blind-audit check for IB/2016/P2/q2E (sanity checks; the proof is in the .md)."""
import itertools, random
from sympy import symbols, Poly, cancel, together, QQ
random.seed(1)
t = symbols('t')
# Extension formula Phi(a/b)=phi(a)/phi(b), tested for the injective map
# phi: Z[t] -> Q(t), t |-> t^2+1.
phi = lambda p: p.subs(t, t**2 + 1)
def rnd(nz=False):
    while True:
        p = sum(random.randint(-3, 3)*t**i for i in range(3)) + 0*t
        if not nz or p != 0:
            return p
Phi = lambda a, b: cancel(phi(a)/phi(b))
for _ in range(60):
    a, c = rnd(), rnd(); b, d, k = rnd(True), rnd(True), rnd(True)
    if a == 0: a = t
    assert cancel(Phi(a, b) - Phi((a*k).expand(), (b*k).expand())) == 0      # well defined
    assert cancel(Phi((a*d+b*c).expand(), (b*d).expand()) - Phi(a, b) - Phi(c, d)) == 0
    assert cancel(Phi((a*c).expand(), (b*d).expand()) - Phi(a, b)*Phi(c, d)) == 0
    assert Phi(a, b) != 0                                                   # injective
print("Phi(a/b)=phi(a)/phi(b): well defined, additive, multiplicative, injective on 60 samples")
# Counterexample psi: Z -> Z/2.  An extension needs s = Psi(1/2) with psi(2)*s = 1.
sols = [s for s in range(2) if (2*s) % 2 == 1]
assert sols == []
print("no s in Z/2 with psi(2)*s = 1, so Z -> Z/2 does not extend to Q")
# Second example: the inclusion Z -> Z is injective but 2 has no inverse in Z.
assert not any(2*s == 1 for s in range(-10, 11))
print("inclusion Z -> Z: 2s = 1 has no integer solution (parity)")
