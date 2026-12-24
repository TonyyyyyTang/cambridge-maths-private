import mpmath as mp
mp.mp.dps=25
F=lambda x: mp.e**(-abs(x))
Ft=lambda k: 2*mp.quad(lambda x:mp.e**(-x)*mp.cos(k*x),mp.linspace(0,60,61))
for k in (0,1,3): assert abs(Ft(k)-mp.mpf(2)/(1+k*k))<1e-15
# the sum evaluated directly (accelerated by nsum)
S=1+2*mp.nsum(lambda n:1/(1+n*n),[1,mp.inf]); print(S, mp.pi*mp.coth(mp.pi)); assert abs(S-mp.pi*mp.coth(mp.pi))<1e-15
# summation formula at non-trivial tau, and for a second function (Gaussian)
for t in (mp.mpf('0.7'),mp.mpf(3)):
    g=mp.fsum(F(2*n*mp.pi+t) for n in range(-15,16))
    r=(1/mp.pi)*(1+2*mp.fsum(mp.cos(n*t)/(1+n*n) for n in range(1,20001)))
    print(t,g,r); assert abs(g-r)<1e-7
    H=lambda x: mp.e**(-(x-1)**2/2)           # not even: tests the sign convention
    Ht=lambda k: mp.sqrt(2*mp.pi)*mp.e**(-k*k/mp.mpf(2)-1j*k)
    a=mp.fsum(H(2*n*mp.pi+t) for n in range(-5,6)); b=mp.fsum(Ht(n)*mp.e**(1j*n*t) for n in range(-15,16))/(2*mp.pi)
    assert abs(a-b)<1e-18
print("all checks passed")
