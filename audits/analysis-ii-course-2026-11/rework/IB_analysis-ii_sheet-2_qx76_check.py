"""Blind audit check for IB/analysis-ii/sheet-2/qx76.

Runs the construction of the proof in V = real polynomials, e_k = x^{k-1},
with the L^2[0,1] norm, where distances to V_n are computable from Gram matrices.
Illustrates the construction; the proof for an arbitrary norm is in the .md file.
"""
import sympy as sp

N = 9
H = lambda i, j: sp.Rational(1, i + j - 1)                # <e_i,e_j>

def dist2(coef, m):
    """squared distance of sum coef[i] e_i (dict, 1-based) to V_m, exact"""
    idx = list(coef)
    q = sum(coef[i]*coef[j]*H(i, j) for i in idx for j in idx)
    if m == 0:
        return q
    G = sp.Matrix(m, m, lambda i, j: H(i + 1, j + 1))
    b = sp.Matrix(m, 1, lambda i, _: sum(coef[k]*H(i + 1, k) for k in idx))
    return q - (b.T*G.inv()*b)[0]

d2 = [dist2({n + 1: sp.Integer(1)}, n) for n in range(N)]  # d_n^2, n=0..N-1
for n in range(N):
    assert d2[n] == sp.Rational(1, (2*n + 1)*sp.binomial(2*n, n)**2) and d2[n] > 0

# lambda_k rational with lambda_k ||e_k|| <= 2^-k min(1, lambda_{j+1} d_j : j+1<k)
lam = {}
for k in range(1, N + 1):
    bound2 = min([sp.Integer(1)] + [lam[j + 1]**2*d2[j] for j in range(k - 1)])
    target = sp.sqrt(bound2/H(k, k))/2**k
    q = sp.Integer(2)**(sp.floor(sp.log(sp.N(target, 40), 2)))
    assert q > 0 and q**2*H(k, k) <= bound2/4**k
    lam[k] = q
for m in range(N - 1):
    tail = sum(lam[k]*sp.sqrt(H(k, k)) for k in range(m + 2, N + 1))
    assert sp.N(tail, 40) < sp.N(lam[m + 1]*sp.sqrt(d2[m])/2, 40)
    # partial sums stay at distance >= lambda_{m+1} d_m / 2 from V_m
    for M in range(m + 1, N + 1):
        dd = dist2({k: lam[k] for k in range(1, M + 1)}, m)
        assert dd >= lam[m + 1]**2*d2[m]/4
print("PASS IB/analysis-ii/sheet-2/qx76: partial sums stay a fixed distance from every V_m tested (m<=7)")
