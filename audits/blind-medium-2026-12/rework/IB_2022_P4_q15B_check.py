"""PDE for Phi, transformation to the free equation, and <x> for an explicit accelerated packet."""
import sympy as sp, numpy as np
x,t,X,T=sp.symbols('x t X T',real=True); m,g,hb=sp.symbols('m g hbar',positive=True)
P=sp.Function('Phi')(x,t); ph=sp.exp(-sp.I*m*g*t*(x+g*t**2/6)/hb); psi=P*ph
S=sp.I*hb*sp.diff(psi,t)+hb**2/(2*m)*sp.diff(psi,x,2)-m*g*x*psi
claim=sp.I*hb*(sp.diff(P,t)-g*t*sp.diff(P,x))+hb**2/(2*m)*sp.diff(P,x,2)
assert sp.simplify(sp.expand(S/ph)-claim)==0; print("Phi equation ok")
# explicit normalised free packet: width s, momentum k, centre x0
s,k,x0=sp.Rational(7,10),sp.Rational(13,10),sp.Rational(-2,5)
v={m:sp.Rational(3,2),g:2,hb:sp.Rational(4,5)}
d=1+sp.I*hb*T/(m*s**2)
Th=(sp.pi*s**2)**sp.Rational(-1,4)/sp.sqrt(d)*sp.exp(-(X-x0-hb*k*T/m)**2/(2*s**2*d)+sp.I*k*(X-x0)-sp.I*hb*k**2*T/(2*m))
fr=(sp.I*hb*sp.diff(Th,T)+hb**2/(2*m)*sp.diff(Th,X,2)).subs(v)
assert max(abs(complex(fr.subs({X:a,T:b}))) for a in (-1.1,.3,1.7) for b in (.2,.9))<1e-10
ps=(Th.subs({X:x+g*t**2/2,T:t})*ph)
e=(sp.I*hb*sp.diff(ps,t)+hb**2/(2*m)*sp.diff(ps,x,2)-m*g*x*ps).subs(v)
assert max(abs(complex(e.subs({x:a,t:b}))) for a in (-1.1,.3,1.7) for b in (.2,.9))<1e-10; print("accelerated packet solves Schrodinger eq. with U=mgx")
f=sp.lambdify((x,t),ps.subs(v),'numpy'); fp=sp.lambdify((x,t),(-sp.I*hb*sp.diff(ps,x)).subs(v),'numpy')
q=np.linspace(-40,40,400001); h=q[1]-q[0]; V=float((hb*k/m).subs(v))
for b in (0.,.5,1.,2.):
    u=f(q,b); n=(abs(u)**2).sum()*h; mx=(q*abs(u)**2).sum()*h; mp=(u.conj()*fp(q,b)).sum().real*h
    print(f"t={b}: norm {n:.8f} <x> {mx:.8f} predicted {float(x0)+V*b-b*b:.8f}; <p>+mgt {mp+3*b:.8f} const {1.5*V:.8f}")
    assert abs(n-1)<1e-8 and abs(mx-(float(x0)+V*b-b*b))<1e-7 and abs(mp+3*b-1.5*V)<1e-7
print("ALL OK")
