import mpmath as mp
mp.mp.dps=25
def f(z):  # direct sum with Euler-Maclaurin tails via Hurwitz-type zeta: sum_{n>=0}1/(z+n)^2 = psi'(z)
    N=60
    s=mp.fsum(1/(z-n)**2 for n in range(-N,N+1))
    tail=lambda a:1/a+1/(2*a**2)+1/(6*a**3)-1/(30*a**5)+1/(42*a**7)  # sum_{j>=0}1/(a+j)^2
    return s+tail(N+1-z)+tail(N+1+z)
for z in [mp.mpc(.3,.2),mp.mpc(-1.4,.9),mp.mpc(.5,0),mp.mpc(2.2,-3)]:
    assert abs(f(z+1)-f(z))<1e-13
print("f(z+1)=f(z): OK")
tp=2j*mp.pi
g=lambda z:f(mp.log(z)/tp)
R=lambda z:-4*mp.pi**2*z/(z-1)**2
for z in [mp.mpc(2,1),mp.mpc(-1,.5),mp.mpc(-3,-2),mp.mpc(-2,0),mp.mpc(.1,.1),mp.mpc(1.1,-.05),mp.mpc(1e-3,2e-3)]:
    assert abs(g(z)-R(z))<1e-11*(1+abs(R(z)))
print("g(z) = -4 pi^2 z/(z-1)^2 at test points: OK")
for x in [-.2,-1,-7]:
    a,b=g(mp.mpc(x,1e-12)),g(mp.mpc(x,-1e-12)); assert abs(a-b)<1e-9 and abs(a-g(mp.mpc(x,0)))<1e-9
print("continuous across the negative axis: OK")
def coeff(k,r=mp.mpf('.3'),M=64):
    return mp.fsum(g(1+r*mp.expjpi(2*mp.mpf(j)/M))*(r*mp.expjpi(2*mp.mpf(j)/M))**(-k) for j in range(M))/M
c={k:coeff(k) for k in range(-4,2)}
print("Laurent coefficients / (4 pi^2) at z=1:",{k:mp.nstr(mp.chop(v/(4*mp.pi**2),1e-10),8) for k,v in c.items()})
assert abs(c[-2]+4*mp.pi**2)<1e-9 and abs(c[-1]+4*mp.pi**2)<1e-9 and max(abs(c[k]) for k in(-4,-3,0,1))<1e-9
