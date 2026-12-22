"""Auditor's checks for IB/2024/P4/q11G (written blind)."""
import sympy as sp, numpy as np
x,a,ph=sp.symbols('x a phi',real=True); f=sp.Function('f',positive=True)(x)
s=sp.Matrix([x,f*sp.cos(ph),f*sp.sin(ph)]); p,q=s.diff(x),s.diff(ph); n=p.cross(q)
E,F,G=p.dot(p),p.dot(q),q.dot(q)
K=(s.diff(x,2).dot(n)*s.diff(ph,2).dot(n)-s.diff(x,ph).dot(n)**2)/n.dot(n)/(E*G-F**2)
fp=f.diff(x)
assert sp.simplify(K+f.diff(x,2)/(f*(1+fp**2)**2))==0; print("K = -f''/(f(1+f'^2)^2): ok")
assert sp.simplify(sp.diff(fp/sp.sqrt(1+fp**2),x)-f.diff(x,2)/(1+fp**2)**sp.Rational(3,2))==0
print("K dA = -d/dx[f'/sqrt(1+f'^2)] dx dphi: ok")
A=sp.symbols('A',positive=True)
h=sp.sqrt(1-(3-x)**2); d=h.diff(x)
for av in (sp.Rational(1,5),sp.Rational(1,2),sp.Rational(4,5),sp.Integer(1)):
    m=d.subs(x,2+av); direct=sp.simplify(-2*sp.pi*m/sp.sqrt(1+m**2))
    gb=2*sp.pi-2*sp.pi*(1-(av-1))
    assert sp.simplify(direct-gb)==0 and sp.simplify(direct-2*sp.pi*(av-1))==0
    print("a =",av,": direct =",direct,", Gauss-Bonnet =",gb)
# explicit numeric profile with C^2 joins on [2-a,2+a] (monotone f' up then down)
from scipy.integrate import quad
from scipy.optimize import brentq
for av,b in ((0.5,0.3),(1.0,0.4)):
    m=(1-av)/np.sqrt(2*av-av**2); H=np.sqrt(2*av-av**2)
    c2=-1/H**3
    # f' = quintic-type bump: f'(s)=m*S(s)+ c2*2a*T(s)+ k*B(s), s in [0,1]
    S=lambda s:s**3*(4-3*s); T=lambda s:s**3*(s-1); B=lambda s:s**2*(1-s)**2
    I=lambda g:quad(g,0,1)[0]*2*av
    k=(H-b-m*I(S)-c2*2*av*I(T))/I(B)
    g=lambda s:m*S(s)+c2*2*av*T(s)+k*B(s)
    dg=lambda s,e=1e-6:(g(s+e)-g(s-e))/(2*e)/(2*av)
    ff=lambda s:b+quad(g,0,s)[0]*2*av
    ss=np.linspace(1e-3,1-1e-3,400); sg=np.sign([dg(t) for t in ss])
    val=quad(lambda s:-dg(s)/(ff(s)*(1+g(s)**2)**2)*ff(s)*np.sqrt(1+g(s)**2)*2*np.pi*2*av,0,1)[0]
    print("profile a=%s b=%s: f'' sign changes=%d, start sign %+d, int K=%.8f, 2pi(a-1)=%.8f"%(av,b,(np.diff(sg)!=0).sum(),sg[0],val,2*np.pi*(av-1)))
    assert abs(val-2*np.pi*(av-1))<1e-6 and (np.diff(sg)!=0).sum()==1 and sg[0]>0
# geodesic curvature of circle x=2+a on unit sphere: |k_g| = |cot theta|, cos theta=a-1
assert sp.solve(sp.Eq(a-1,0),a)==[1]; print("circle x=2+a is great circle only for a=1")
print("all checks passed")
