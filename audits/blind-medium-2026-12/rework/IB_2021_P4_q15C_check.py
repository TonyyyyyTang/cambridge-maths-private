from sympy import *
x,y,z=symbols('x y z',real=True); h,M,w=symbols('hbar M omega',positive=True)
V=(x,y,z); f=Function('f')(x,y,z)
p=lambda u,v:-I*h*diff(u,v)
Lx=lambda u:y*p(u,z)-z*p(u,y)
Ly=lambda u:z*p(u,x)-x*p(u,z)
Lz=lambda u:x*p(u,y)-y*p(u,x)
Lp=lambda u:Lx(u)+I*Ly(u); Lm=lambda u:Lx(u)-I*Ly(u)
L2=lambda u:Lx(Lx(u))+Ly(Ly(u))+Lz(Lz(u))
H=lambda u:sum(p(p(u,v),v) for v in V)/(2*M)+M*w**2*(x*x+y*y+z*z)*u/2
z0=lambda e:simplify(expand(e))==0
com=lambda A,B,u:A(B(u))-B(A(u))
assert z0(com(Lz,Lp,f)-h*Lp(f)) and z0(com(Lz,Lm,f)+h*Lm(f))
assert z0(com(L2,Lp,f)) and z0(com(L2,Lm,f)) and z0(com(L2,Lz,f))
assert z0(com(H,Lz,f)) and z0(com(H,Lx,f)) and z0(com(H,Ly,f))
g=exp(-M*w*(x*x+y*y+z*z)/(2*h))
assert z0(H(g)-Rational(3,2)*h*w*g) and z0(Lz(g)) and z0(L2(g))
s0=z*g; sp=Lp(s0); sm=Lm(s0)
assert z0(sp+h*(x+I*y)*g) and z0(sm-h*(x-I*y)*g)
for s,m in((s0,0),(sp,1),(sm,-1)):
    assert z0(Lz(s)-m*h*s) and z0(L2(s)-2*h*h*s) and z0(H(s)-Rational(5,2)*h*w*s)
print("PASS: commutators on arbitrary f; ground state; first excited states m=0,+1,-1, l=1, E=5/2")
