import mpmath as mp
fh=lambda n:2*mp.quad(lambda x:mp.exp(-x)*mp.cos(n*x),mp.linspace(0,40,81))
for n in(0,1,3): assert abs(fh(n)-mp.mpf(2)/(1+n*n))<1e-10
print("fhat(n)=2/(1+n^2) ok")
s=mp.nsum(lambda n:1/(n*n+1),[-mp.inf,mp.inf]); print("direct sum",s,"pi coth pi",mp.pi*mp.coth(mp.pi)); assert abs(s-mp.pi*mp.coth(mp.pi))<1e-10
# full identity at general x
for x in(0.4,2.0,5.5):
    g=mp.nsum(lambda k:mp.exp(-abs(x+2*mp.pi*k)),[-mp.inf,mp.inf])
    N=20000; h=(1+2*mp.fsum(mp.cos(n*x)/(1+n*n) for n in range(1,N)))/mp.pi
    print(x,g,h,mp.cosh(mp.pi-x)/mp.sinh(mp.pi)); assert abs(g-h)<1e-6 and abs(g-mp.cosh(mp.pi-x)/mp.sinh(mp.pi))<1e-10
print("OK")
