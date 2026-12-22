"""Numerical checks for the blind rework of IB/2005/P1/q11B."""
from mpmath import mp, mpf, zeta, nsum, inf
mp.dps = 30

def S(N, x):
    return sum(mpf(n) ** (-1 - x) for n in range(1, N + 1))

# On [d,1]: 0 <= f - S_N <= sum_{n>N} n^{-1-d} <= N^{-d}/d (the uniform tail bound).
for d in (mpf('0.1'), mpf('0.3'), mpf('0.7')):
    for N in (10, 100, 1000):
        tail_d = zeta(1 + d) - S(N, d)
        assert 0 < tail_d <= mpf(N) ** (-d) / d
        for j in range(6):
            x = d + (1 - d) * mpf(j) / 5
            t = zeta(1 + x) - S(N, x)
            assert 0 < t <= tail_d * (1 + mpf(10) ** -20)
# Not uniform on the whole of (0,1]: S_{2N}-S_N >= N(2N)^{-1-x} -> 1/2 as x -> 0.
for N in (10, 100, 1000):
    x = mpf(10) ** -8
    diff = S(2 * N, x) - S(N, x)
    assert diff >= N * mpf(2 * N) ** (-1 - x) > mpf('0.499')
# Continuity of the sum at sample points, including the endpoint 1 from the left.
for x0 in (mpf('0.05'), mpf('0.5'), mpf(1)):
    gaps = [abs(zeta(1 + x0 - h) - zeta(1 + x0)) for h in (mpf('1e-3'), mpf('1e-5'), mpf('1e-7'))]
    assert gaps[0] > gaps[1] > gaps[2] and gaps[2] < mpf('1e-4')
print("PASS uniform tail bound on [d,1], failure of uniformity on (0,1], continuity samples")
