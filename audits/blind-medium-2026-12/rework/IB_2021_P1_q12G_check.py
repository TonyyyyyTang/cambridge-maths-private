import mpmath as mp
mp.mp.dps=25
def c(f,n,r,N=512):
    # trapezoidal rule for (1/2 pi i) oint_{|z|=r} f z^{-n-1} dz
    return sum(f(r*mp.expjpi(2*mp.mpf(k)/N))*(r*mp.expjpi(2*mp.mpf(k)/N))**(-n) for k in range(N))/N
f=lambda z:1/(z*(z-1))
for n in range(-6,5):
    assert abs(c(f,n,mp.mpf('0.5'))-(-1 if n>=-1 else 0))<1e-15
    assert abs(c(f,n,mp.mpf(2))-(1 if n<=-2 else 0))<1e-15
g=lambda z:mp.expm1(z)/(z*mp.log(1+z))
print("g coeffs n=-3..1:",[mp.nstr(c(g,n,mp.mpf('0.5')).real,12) for n in range(-3,2)])
assert abs(c(g,-1,mp.mpf('0.5'))-1)<1e-15 and abs(c(g,-2,mp.mpf('0.5')))<1e-15 and abs(c(g,-3,mp.mpf('0.5')))<1e-15
h=lambda z:mp.sin(z)*mp.sin(1/z)
for k in range(0,6):
    s=(-1)**k*mp.nsum(lambda m:1/(mp.factorial(2*m+1)*mp.factorial(2*m+2*k+1)),[0,20])
    v=c(h,-2*k,mp.mpf(1)); assert abs(v-s)<1e-18 and abs(s)>1e-10
    assert abs(c(h,-2*k-1,mp.mpf(1)))<1e-20
print("Laurent coefficients of f on both annuli, res g=1, res h=0, even negative h-coefficients nonzero: OK")
