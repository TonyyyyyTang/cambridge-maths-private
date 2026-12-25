import sympy as sp, numpy as np
x,t=sp.symbols('x t',real=True); l,c,A,al,m=sp.symbols('l c A alpha mu',positive=True)
k=sp.pi*c/l; s2=2*sp.sqrt(2)
yb=A*t*sp.exp(-k*t)*sp.sin(sp.pi*x/l)
T3=al/(34*k**2)*(4*sp.cos(k*t)+sp.sin(k*t)-sp.exp(-k*t)*(4*sp.cos(s2*k*t)+5/s2*sp.sin(s2*k*t)))
yc=yb+T3*sp.sin(3*sp.pi*x/l)
op=lambda y:sp.diff(y,t,2)+2*k*sp.diff(y,t)-c**2*sp.diff(y,x,2)
for n,y,F in (('b',yb,0),('c',yc,al*sp.sin(3*sp.pi*x/l)*sp.cos(k*t))):
    print(n,'PDE',sp.simplify(op(y)-F),'IC',sp.simplify(y.subs(t,0)),sp.simplify(sp.diff(y,t).subs(t,0)-A*sp.sin(sp.pi*x/l)),'BC',y.subs(x,0),sp.simplify(y.subs(x,l)))
ys=al/(34*k**2)*(4*sp.cos(k*t)+sp.sin(k*t))*sp.sin(3*sp.pi*x/l)
E=sp.integrate(sp.expand(m/2*sp.diff(ys,t)**2+m*c**2/2*sp.diff(ys,x)**2),(x,0,l))
Ec=m*l*al**2/(4624*k**2)*(85+60*sp.cos(2*k*t)+32*sp.sin(2*k*t))
print('E:',sp.simplify(sp.expand_trig(E-Ec)))
d=sp.atan(sp.Rational(8,15)); Ed=m*l*al**2/(272*k**2)*(5+4*sp.cos(2*k*t-d))
print('E alt:',sp.simplify(sp.expand_trig(Ec-Ed)))
# steady energy balance over a period: work by force = dissipation
yt=sp.diff(ys,t); per=2*sp.pi/k
P=sp.integrate(sp.expand(sp.integrate(sp.expand(m*al*sp.sin(3*sp.pi*x/l)*sp.cos(k*t)*yt-2*k*m*yt**2),(x,0,l))),(t,0,per))
print('period energy balance:',sp.simplify(P))
