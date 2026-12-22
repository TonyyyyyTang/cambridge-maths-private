"""Blind-audit check for IB/2015/P3/q17A: thick shell, thin limit, two-shell potential."""
import sympy as sp
r,s,a,D,c,e0=sp.symbols('r s a Delta c epsilon0',positive=True)
lam,Q,K=sp.symbols('lambda Q K',real=True)
b=sp.symbols('b',positive=True)
Qtot=sp.integrate(4*sp.pi*s**2*lam/s,(s,a,b))
assert sp.simplify(Qtot-2*sp.pi*lam*(b**2-a**2))==0
Em=Q/(4*sp.pi*e0*r**2)*(r**2-a**2)/(b**2-a**2)
Eo=Q/(4*sp.pi*e0*r**2)
divr=lambda F:sp.diff(r**2*F,r)/r**2
assert sp.simplify(divr(Em).subs(Q,Qtot)-lam/r/e0)==0 and divr(Eo)==0
assert Em.subs(r,a)==0 and sp.simplify((Em-Eo).subs(r,b))==0
assert sp.simplify(sp.diff(Em,r)-Q*a**2/(2*sp.pi*e0*r**3*(b**2-a**2)))==0  # increasing (Q>0)
assert sp.simplify(sp.diff(Em,r,2)+3*Q*a**2/(2*sp.pi*e0*r**4*(b**2-a**2)))==0  # concave
# thin limit
sig=(Qtot/(4*sp.pi*a**2)).subs(b,a+D)
assert sp.simplify(sig-lam*D/a*(1+D/(2*a)))==0
assert sp.simplify(sp.limit(sig.subs(lam,K/D),D,0)-K/a)==0      # K=lambda*Delta fixed
assert sp.limit(sig,D,0)==0                                      # lambda fixed: sigma -> 0
jump=(Eo.subs(Q,4*sp.pi*a**2*(K/a))).subs(r,a)-0
assert sp.simplify(jump-(K/a)/e0)==0
# potential of -Q at c, +Q at a, c<a, by superposition of single-shell potentials
def shell(q,R,rr): return q/(4*sp.pi*e0*R) if rr=='in' else q/(4*sp.pi*e0*r)
out=shell(Q,a,'o')+shell(-Q,c,'o'); mid=shell(Q,a,'in')+shell(-Q,c,'o'); inn=shell(Q,a,'in')+shell(-Q,c,'in')
k=Q/(4*sp.pi*e0)
assert sp.simplify(out)==0 and sp.simplify(mid-k*(1/a-1/r))==0 and sp.simplify(inn-k*(1/a-1/c))==0
assert sp.simplify(mid.subs(r,a)-out)==0 and sp.simplify(mid.subs(r,c)-inn)==0
assert sp.simplify(-sp.diff(mid,r)+k/r**2)==0                    # field -Q/(4 pi e0 r^2)
vals={Q:1,e0:1,a:2,c:1}
assert inn.subs(vals)<mid.subs(vals).subs(r,sp.Rational(3,2))<0
# slope jumps -[phi']=sigma/e0 on each shell
assert sp.simplify(-(0-sp.diff(mid,r).subs(r,a))-Q/(4*sp.pi*a**2)/e0)==0
assert sp.simplify(-(sp.diff(mid,r).subs(r,c)-0)+Q/(4*sp.pi*c**2)/e0)==0
print("PASS IB/2015/P3/q17A: Q, E in three regions, sigma=lambda Delta/a, jump sigma/e0, potential")
