import sympy as sp, mpmath as mp
mp.mp.dps=30
def th(x,t,N=60): return mp.fsum(mp.exp(-mp.pi*n*n*t+2j*mp.pi*n*x) for n in range(-N,N+1))
for x,t in [(0.3,0.2),(0.71,1.1),(mp.mpc(0.2,0.4),0.5),(0.05,0.13)]:
    x=mp.mpmathify(x); t=mp.mpf(t); f=th(x,t)
    assert abs(th(x+1,t)-f)<1e-20
    assert abs(th(x+1j*t,t)-mp.exp(mp.pi*t-2j*mp.pi*x)*f)<1e-18*(1+abs(f))
    # heat equation by numerical differentiation of the summed function
    assert abs(mp.diff(lambda s:th(x,s),t)-mp.diff(lambda y:th(y,t),x,2)/(4*mp.pi))<1e-8
    P=mp.fsum(mp.exp(-mp.pi*(x-n)**2/t) for n in range(-30,31))/mp.sqrt(t)   # Poisson form
    assert abs(P-f)<1e-15
assert abs(mp.quad(lambda x:th(x,mp.mpf('0.3')),[0,0.5,1])-1)<1e-15
# independent recovery of a_n from the functional equation: a_{n+1}=e^{-(2n+1)pi t}a_n
n,t=sp.symbols('n t',real=True); a=lambda k:sp.exp(-sp.pi*k**2*t)
assert sp.simplify(a(n+1)/a(n)-sp.exp(-(2*n+1)*sp.pi*t))==0
# t->0+: weak limit is the Dirac comb, pointwise limit 0 off the integers
phi=lambda x: mp.exp(mp.cos(2*mp.pi*x)+mp.sin(4*mp.pi*x)/2)
for t in ('0.01','0.001','0.0001'):
    t=mp.mpf(t); G=lambda x:mp.fsum(mp.exp(-mp.pi*(x-k)**2/t) for k in (-1,0,1))/mp.sqrt(t)
    v=mp.quad(lambda x:G(x)*phi(x),[-.5,-.1,-.03,0,.03,.1,.5]); print('t',t,'weak integral',mp.nstr(v,10),'phi(0)',mp.nstr(phi(0),10),'theta(0.3)',mp.nstr(G(mp.mpf('0.3')),5))
assert abs(v-phi(0))<1e-2
print("ALL PASS")
