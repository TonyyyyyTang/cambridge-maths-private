"""Neyman-Pearson test of uniform against 3(1-x^2)/4 on [-1,1]."""
from sympy import symbols, integrate, Rational as R, solve
import numpy as np
x, c = symbols("x c", positive=True)
f0, f1 = R(1, 2), R(3, 4)*(1-x**2)
assert integrate(f1, (x, -1, 1)) == 1
assert solve(integrate(f0, (x, -c, c))-R(1, 20), c) == [R(1, 20)]
pw = integrate(f1, (x, -R(1, 20), R(1, 20)))
assert pw == R(1199, 16000) and float(pw) == 0.0749375
assert (f1/f0).subs(x, R(1, 20)) == R(1197, 800)
# discretised best region of null mass 0.05: take the largest likelihood ratios
N = 400000; g = -1+(np.arange(N)+.5)*2/N
idx = np.argsort(-(1-g**2), kind="stable")[:N//20]
assert abs(g[idx]).max() < .05+1e-5
assert abs((.75*(1-g[idx]**2)*2/N).sum()-float(pw)) < 1e-9
# competitors of size 0.05 (shifted intervals and the two tails) have less power
for a in (-1, -.5, -.04, 0, .3, .9):
    assert integrate(f1, (x, a, a+R(1, 10))) < pw
assert 2*integrate(f1, (x, R(19, 20), 1)) < pw
print("critical region |x| <= 1/20, power", pw, float(pw))
print("PASS IB/2018/P2/q8H")
