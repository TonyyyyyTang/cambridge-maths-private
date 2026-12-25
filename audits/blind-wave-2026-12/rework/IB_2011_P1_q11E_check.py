from mpmath import mp, mpf, zeta, diff, nsum, log, inf
mp.dps=25
for s in (mpf('1.3'),mpf(2),mpf('3.7')):
    a=diff(zeta,s)                                   # derivative of the sum
    # term sum: partial sum plus integral/Euler-Maclaurin tail
    N=2000; g=lambda n:log(n)/n**s
    S=mp.fsum(g(n) for n in range(2,N))
    tail=N**(1-s)*(log(N)/(s-1)+1/(s-1)**2)+g(N)/2-diff(g,N)/12
    b=-(S+tail); assert abs(a-b)<1e-12,(s,a,b)
    print("s =",s," zeta'(s) =",mp.nstr(a,14)," -sum log n/n^s =",mp.nstr(b,14))
for e in (mpf('.05'),mpf('.5'),mpf(2)):              # majorant used in the M-test
    assert all(log(n)/n**(1+e)<=2/e*n**(-1-e/2) for n in list(range(1,3000))+[10**k for k in range(4,60,5)])
# uniform tail bound: sum_{n>N} n^-s <= N^-e/e on [1+e,oo)
for e in (mpf('.1'),mpf(1)):
    for N in (1,10,200):
        for s in (1+e,1+2*e,5+e):
            assert zeta(s,N+1)<=mpf(N)**(-e)/e
print("PASS")
