"""Audit check, sheet 2 q3: Laurent expansions of cosec^2 in 0<|z|<pi and pi<|z|<2pi."""
import sympy as sp, mpmath as mp
z,u=sp.symbols('z u')
s=sp.series(1/sp.sin(z)**2,z,0,5).removeO(); print('0<|z|<pi:',sp.expand(s))
assert sp.simplify(s-(z**-2+sp.Rational(1,3)+z**2/15+2*z**4/189))==0
pr=sp.series((u+sp.pi)**-2+(u-sp.pi)**-2,u,0,7).removeO()
for n in range(4): assert sp.simplify(pr.coeff(u,2*n)-2*(2*n+1)/sp.pi**(2*n+2))==0
A=lambda n:(-1)**n*sp.Integer(2)**(2*n+2)*(2*n+1)*sp.bernoulli(2*n+2)/sp.factorial(2*n+2)
assert [A(n) for n in range(3)]==[sp.Rational(1,3),sp.Rational(1,15),sp.Rational(2,189)]
b=lambda n:A(n)-2*(2*n+1)/sp.pi**(2*n+2)
print('Taylor coefficients of G:',[b(n) for n in range(3)],[sp.N(b(n),8) for n in range(3)])
mp.mp.dps=30
def lc(f,n,r,M=2000): return sum(f(r*mp.expjpi(mp.mpf(2)*j/M))*mp.expjpi(-mp.mpf(2)*j*n/M) for j in range(M))/M/mp.mpf(r)**n
f=lambda w:1/mp.sin(w)**2
exp={-6:10*mp.pi**4,-4:6*mp.pi**2,-3:0,-2:3,-1:0,0:mp.mpf(1)/3-2/mp.pi**2,1:0,2:mp.mpf(1)/15-6/mp.pi**4,4:mp.mpf(2)/189-10/mp.pi**6}
for n,v in exp.items():
    x=lc(f,n,4.6); print('annulus pi<|z|<2pi, c_%d ='%n,mp.nstr(x.real,12),'expected',mp.nstr(mp.mpf(v),12)); assert abs(x-v)<1e-10
g=lambda w:f(w)-w**-2-(w+mp.pi)**-2-(w-mp.pi)**-2
mp.mp.dps=40
G0=g(mp.mpf('1e-8')); Gp=g(mp.pi+mp.mpf('1e-8')); Gm=g(-mp.pi+mp.mpf('1e-8'))
print('limits of g at 0, pi, -pi:',mp.nstr(G0,12),mp.nstr(Gp,12),mp.nstr(Gm,12))
assert abs(G0-(mp.mpf(1)/3-2/mp.pi**2))<1e-7 and abs(Gp-(mp.mpf(1)/3-5/(4*mp.pi**2)))<1e-7 and abs(Gm-Gp)<1e-7
r=[sp.N(b(n)/b(n+1),12) for n in (10,20)]; print('radius^2 estimates:',[sp.N(t*(2*n+3)/(2*n+1),10) for t,n in zip(r,(10,20))],'expect',sp.N(4*sp.pi**2,10))
# Taylor series of G converges to g at a point beyond pi
w=mp.mpc(4,3); S=sum(mp.mpf(2*(2*n+1))*(mp.zeta(2*n+2)-1)/mp.pi**(2*n+2)*w**(2*n) for n in range(0,60)) 
print('|w|=5: |series-g| =',mp.nstr(abs(S-g(w)),3)); assert abs(S-g(w))<1e-8
print('ALL ASSERTIONS PASSED')
