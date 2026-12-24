"""Blind audit check: IB/electromagnetism/sheet-3/qx15 (parallel-plate TE wave)."""
import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True)
k,w,c,b,A,mu=sp.symbols('k omega c b A mu_0',positive=True)
n=sp.symbols('n',integer=True)
q=n*sp.pi/b; ph=k*z-w*t
E=sp.Matrix([w*A*sp.sin(q*y)*sp.sin(ph),0,0])
B=sp.Matrix([0,k*A*sp.sin(q*y)*sp.sin(ph),q*A*sp.cos(q*y)*sp.cos(ph)])
X=(x,y,z)
div=lambda F:sp.simplify(sum(sp.diff(F[i],X[i]) for i in range(3)))
curl=lambda F:sp.Matrix([sp.diff(F[2],y)-sp.diff(F[1],z),sp.diff(F[0],z)-sp.diff(F[2],x),sp.diff(F[1],x)-sp.diff(F[0],y)])
assert div(E)==0 and div(B)==0
assert sp.simplify(curl(E)+B.diff(t))==sp.zeros(3,1)
r=sp.simplify(curl(B)-E.diff(t)/c**2)
assert r[1]==0 and r[2]==0
want=A*sp.sin(q*y)*sp.cos(ph)*(w**2/c**2-k**2-q**2)
assert sp.simplify(r[0]-want)==0
print("div E = div B = 0, Faraday: identically; Ampere-Maxwell residual =",sp.factor(want))
disp=k**2+q**2
for f in (E[0],B[1],B[2]):
    g=sum(sp.diff(f,v,2) for v in X)-sp.diff(f,t,2)/c**2
    assert sp.simplify(g.subs(c,w/sp.sqrt(disp)))==0
print("wave equation for each component given omega^2/c^2 = k^2 + n^2 pi^2/b^2: ok")
for y0 in (0,b):
    assert sp.simplify(E[0].subs(y,y0))==0 and sp.simplify(B[1].subs(y,y0))==0
print("E_x = B_y = 0 on y=0,b: ok; n=0 fields:",E.subs(n,0).T,B.subs(n,0).T)
lam=2*sp.pi/k; laminf=2*sp.pi/sp.sqrt(disp)
assert sp.simplify(1/lam**2-1/laminf**2+n**2/(4*b**2))==0
print("wavelength relation: ok")
S=E.cross(B)/mu; T=2*sp.pi/w
avg=[sp.simplify(sp.integrate(sp.expand_trig(s),(t,0,T))/T) for s in S]
assert avg[0]==0 and avg[1]==0
assert sp.simplify(avg[2]-w*k*A**2*sp.sin(q*y)**2/(2*mu))==0
print("time-averaged Poynting vector:",avg)
# general derivation: curl curl F = grad div F - lap F, symbolic fields
F=sp.Matrix([sp.Function('F%d'%i)(x,y,z) for i in range(3)])
g=sum(sp.diff(F[i],X[i]) for i in range(3))
lhs=curl(curl(F)); rhs=sp.Matrix([sp.diff(g,X[i])-sum(sp.diff(F[i],v,2) for v in X) for i in range(3)])
assert sp.simplify(lhs-rhs)==sp.zeros(3,1)
print("curl curl identity: ok")
