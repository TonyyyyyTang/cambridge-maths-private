from sympy import *
k,a=symbols('k a',positive=True); x=symbols('x',real=True); I0=1
R,A,B,T=symbols('R A B T')
L_=exp(I*k*x)+R*exp(-I*k*x); M=A*exp(k*x)+B*exp(-k*x); Rr=T*exp(I*k*x)
eq=[(L_-M).subs(x,-a),diff(L_-M,x).subs(x,-a),(M-Rr).subs(x,a),diff(M-Rr,x).subs(x,a)]
T0=exp(-2*I*k*a)/cosh(2*k*a); R0=-I*exp(-2*I*k*a)*tanh(2*k*a)
A0=T0*exp(I*k*a-k*a)*(1+I)/2; B0=T0*exp(I*k*a+k*a)*(1-I)/2
for v in ((.7,.4),(1.3,1.1),(2.0,.05)):
    s={k:Float(v[0],30),a:Float(v[1],30)}
    sol=solve([e.subs(s) for e in eq],[R,A,B,T],dict=True)[0]
    for u,w in ((R,R0),(A,A0),(B,B0),(T,T0)): assert abs(N(sol[u]-w.subs(s),20))<1e-15
    assert abs(N(abs(sol[T])**2-sech(2*s[k]*s[a])**2))<1e-15 and abs(N(abs(sol[T])**2+abs(sol[R])**2-1))<1e-15
    psi=[f.subs(s).subs(sol) for f in (L_,M,Rr)]; pts=[-a*2,a/3,a*2]
    j=[N(im((conjugate(f)*diff(f,x)).subs(x,p.subs(s)))/s[k]) for f,p in zip(psi,pts)]
    assert max(abs(q-j[2]) for q in j)<1e-14
# continuity equation as an identity: generic psi, real U, 1D
t=symbols('t',real=True); h,m=symbols('hbar m',positive=True)
u=Function('u',real=True)(x,t); w=Function('w',real=True)(x,t); U=Function('U',real=True)(x,t)
psi=u+I*w; c=u-I*w
pt=(-h**2/(2*m)*diff(psi,x,2)+U*psi)/(I*h); ct=(-h**2/(2*m)*diff(c,x,2)+U*c)/(-I*h)
J=-I*h/(2*m)*(c*diff(psi,x)-diff(c,x)*psi)
assert simplify(expand(pt*c+psi*ct+diff(J,x)))==0
print("PASS: matching solution, |T|^2=sech^2(2ka), |R|^2+|T|^2=1, uniform current, continuity identity")
