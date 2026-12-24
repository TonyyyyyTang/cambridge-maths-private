from mpmath import mp, mpf, mpc, quad, quadosc, sin, pi, exp, sqrt, inf, gamma
mp.dps=20
def J(t): return 2*quad(lambda u: exp(-u*u*t)/(1+u**4),[0,1,2,5,inf])/pi   # r=u^2
def brom(t,g=mpf(1)/2):
    # direct Bromwich integral; the integrand at conjugate s is conjugate, so f = Re int_0^inf /pi
    F=lambda y: (exp(mpc(0,y)*t)/((mpc(g,y)**2+1)*sqrt(mpc(g,y)))).real
    G=lambda y: F(y)
    return exp(g*t)*quadosc(G,[0,inf],omega=abs(t))/pi
for t in [mpf('0.5'),mpf(2),mpf(7)]:
    a,b=brom(t),sin(t-pi/4)+J(t); print('t',t,mp.nstr(a,12),mp.nstr(b,12)); assert abs(a-b)<1e-9
for t in [mpf(-1),mpf(-3)]:
    a=brom(t); b=exp(t/2)*quad(lambda y:(exp(mpc(0,y)*t)/((mpc(.5,y)**2+1)*sqrt(mpc(.5,y)))).real,mp.linspace(0,400,801))/pi; print('t',t,'quadosc',a,'| plain quad to y=400',mp.nstr(b,5)); assert abs(b)<1e-6; assert abs(a)<1e-9
assert abs(sin(-pi/4)+J(0))<1e-10
for t in [10,40,160]:
    d=J(t)-1/sqrt(pi*t); print('remainder*t^{5/2}',t,mp.nstr(d*mpf(t)**2.5,8)); assert abs(d)<=gamma(2.5)/pi*mpf(t)**-2.5
print('expected limit',mp.nstr(-gamma(2.5)/pi,8)); print('OK')
