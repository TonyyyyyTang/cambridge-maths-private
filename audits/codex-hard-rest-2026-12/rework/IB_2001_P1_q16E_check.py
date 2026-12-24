import mpmath as mp
mp.mp.dps=20
target=mp.pi*mp.coth(mp.pi)
print('sum =',mp.nsum(lambda n:1/(1+n*n),[-mp.inf,mp.inf]),' pi coth pi =',target)
assert abs(mp.nsum(lambda n:1/(1+n*n),[-mp.inf,mp.inf])-target)<1e-12
# transform by quadrature
for q in (0,1,3): assert abs(mp.quad(lambda x:mp.e**(-abs(x))*mp.expj(-q*x),[-60,0,60])-mp.mpf(2)/(1+q*q))<1e-12
# formula for e^{-|x|}: f = cosh(pi-tau)/sinh(pi) on [0,2pi]
for tau in (0.7,2.0,5.5):
    d=sum(mp.e**(-abs(2*n*mp.pi+tau)) for n in range(-12,13))
    s=(1+2*sum(mp.cos(n*tau)/(1+n*n) for n in range(1,20001)))/mp.pi
    assert abs(d-mp.cosh(mp.pi-tau)/mp.sinh(mp.pi))<1e-12 and abs(d-s)<1e-7
# non-even F tests the sign convention: F=(1+x)exp(-(x-1)^2/2), transform by quadrature
F=lambda x:(1+x)*mp.e**(-(x-1)**2/2)
Fh={n:mp.quad(lambda x:F(x)*mp.expj(-n*x),[-14,-5,0,1,2,7,16]) for n in range(-9,10)}
for tau in (0,0.7,3.1):
    l=sum(F(2*n*mp.pi+tau) for n in range(-4,5)); r=sum(Fh[n]*mp.expj(n*tau) for n in Fh)/(2*mp.pi)
    print('tau',tau,mp.nstr(l,14),mp.nstr(r,14)); assert abs(l-r)<1e-9
