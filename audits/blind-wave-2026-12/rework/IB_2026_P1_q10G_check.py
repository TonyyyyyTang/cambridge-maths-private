import numpy as np, mpmath as mp
# (d)(i): quadrature of a partial sum, against 0 with tail bound pi*sum_{n>N} n^-4
N = 12
val = mp.quad(lambda x: mp.fsum(mp.cos(n**3*x)/mp.mpf(n)**4 for n in range(1,N+1)), mp.linspace(0,mp.pi,600))
print("int S_12 =", mp.nstr(val,5), " tail bound", float(mp.pi/(3*N**3))); assert abs(val) < 1e-10
# control: the same quadrature on (0,1) must equal the nonzero termwise value
c = mp.quad(lambda x: mp.fsum(mp.cos(n**3*x)/mp.mpf(n)**4 for n in range(1,N+1)), mp.linspace(0,1,300))
assert abs(c-mp.fsum(mp.sin(n**3)/mp.mpf(n)**7 for n in range(1,N+1))) < 1e-10
# (d)(ii): blocks n=N+1..2N at x=1/(8N^3)
for M in (1,2,10,100,1000,100000):
    n = np.arange(M+1,2*M+1,dtype=float); b = np.sum(np.sin(n**3/(8*M**3))/n)
    print(M, "block %.5f >= %.5f" % (b, np.sin(1/8)/2)); assert b >= np.sin(1/8)/2
# (c) dyadic bound for sum n^-a
for a in (1.1,1.5,3):
    s = float(mp.zeta(a)); assert s <= 1/(1-2**(1-a)); 
print("zeta(a) <= 1/(1-2^(1-a)): ok")
