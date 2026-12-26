"""Propagate the game itself (net gain, next tosser), absorb on first return to gain 0."""
import numpy as np
def game(p1, p2, steps):
    M = steps+2; up = np.zeros(2*M+1); dn = np.zeros(2*M+1)   # up: A1 to toss, dn: A2 to toss
    up[M] = 1; ret = 0
    for _ in range(steps):
        w = up*p1 + dn*p2; l = up*(1-p1) + dn*(1-p2)
        up = np.zeros_like(w); dn = np.zeros_like(l)
        up[1:] = w[:-1]; dn[:-1] = l[1:]
        ret += up[M] + dn[M]; up[M] = dn[M] = 0
    return ret
def claim(p1, p2): return p1+p2 if p1+p2 <= 1 else (1-p1)*(p1+p2)/p2
for p in [(.3,.3),(.2,.6),(.6,.1),(.7,.6),(.5,.9),(.9,.4),(.35,.9)]:
    g, c = game(*p, 3000), claim(*p); print(p, round(g,10), round(c,10)); assert abs(g-c) < 1e-6
for s in (1000, 4000, 16000): print("critical (.3,.7), steps", s, "1-return =", 1-game(.3,.7,s))
