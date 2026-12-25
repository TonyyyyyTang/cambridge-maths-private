"""Biased walk on Z (up 0.7, down 0.3), a transient irreducible chain.
Law of V_0 by direct dynamic programming on (position, visits), compared with a geometric law
whose parameter comes from an independent first-return computation; also P^n(0,j) -> 0."""
import numpy as np
p, q, N, K = 0.7, 0.3, 1200, 60
W = 2*N + 3; o = N + 1
d = np.zeros((W, K)); d[o, 1] = 1.0            # visits counted from n=0
for n in range(N):
    e = np.zeros_like(d)
    e[1:] += p*d[:-1]; e[:-1] += q*d[1:]
    h = e[o].copy(); e[o, 0] = 0; e[o, 1:] = h[:-1]; e[o, -1] += h[-1]
    d = e
law = d.sum(0)
# return probability by taboo chain
t = np.zeros(W); t[o+1] = p; t[o-1] = q; f = 0.0
for n in range(N):
    u = np.zeros(W); u[1:] += p*t[:-1]; u[:-1] += q*t[1:]
    f += u[o]; u[o] = 0; t = u
print("return probability f =", f, "(theory 0.6)")
geo = np.array([0] + [f**(k-1)*(1-f) for k in range(1, 30)])
err = np.abs(law[:30]-geo).max(); print("max |P(V=k)-f^(k-1)(1-f)|, k<30:", err)
assert abs(f-0.6) < 1e-9 and err < 1e-9
# P^n(i,j): sums equal h_ij/(1-f), terms -> 0
v = np.zeros(W); v[o] = 1; S = v.copy(); 
for n in range(N):
    u = np.zeros(W); u[1:] += p*v[:-1]; u[:-1] += q*v[1:]; v = u; S += v
for j in (-3, -1, 0, 2, 5):
    h = 1 if j >= 0 else (q/p)**(-j)
    assert abs(S[o+j]-h/(1-f)) < 1e-9
print("sum_n P^n(0,j) = P(hit j)/(1-f) for j=-3,-1,0,2,5; max_j P^1200(0,|j|<=5) =", v[o-5:o+6].max())
assert v[o-5:o+6].max() < 1e-30
print("PASS")
