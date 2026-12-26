import sympy as sp
v,c,lam,e0=sp.symbols('v c lambda epsilon0',positive=True); y,Z=sp.symbols('y z',real=True)
g=1/sp.sqrt(1-v**2/c**2); mu0=1/(e0*c**2)
L=sp.Matrix([[g,-g*v/c,0,0],[-g*v/c,g,0,0],[0,0,1,0],[0,0,0,1]])
def F(E,B): return sp.Matrix([[0,-E[0]/c,-E[1]/c,-E[2]/c],[E[0]/c,0,B[2],-B[1]],[E[1]/c,-B[2],0,B[0]],[E[2]/c,B[1],-B[0],0]])
E=sp.symbols('E1:4'); B=sp.symbols('B1:4'); Li=L.inv()
Fp=Li.T*F(E,B)*Li
Ep=[E[0],g*(E[1]-v*B[2]),g*(E[2]+v*B[1])]; Bp=[B[0],g*(B[1]+v*E[2]/c**2),g*(B[2]-v*E[1]/c**2)]
assert sp.simplify(Fp-F(Ep,Bp))==sp.zeros(4)
# independent check: force covariance q F_{mu nu} u^nu for general velocity
w=sp.symbols('w1:4'); U=sp.Matrix([c,*w]); assert sp.simplify(Fp*(L*U)-Li.T*(F(E,B)*U))==sp.zeros(4,1)
# with F_{mu nu}u^nu giving E+wxB in the spatial slots
f=F(E,B)*U; wv=sp.Matrix(w); lor=sp.Matrix(E)+wv.cross(sp.Matrix(B)); assert sp.simplify(f[1:,0]-lor)==sp.zeros(3,1)
# wire
s2=y**2+Z**2; k=lam/(2*sp.pi*e0*s2); sub=dict(zip(E+B,(0,k*y,k*Z,0,0,0)))
E1=[sp.simplify(sp.sympify(q).subs(sub)) for q in Ep]; B1=[sp.simplify(sp.sympify(q).subs(sub)) for q in Bp]
t=sp.symbols('t'); circ={y:2*sp.cos(t),Z:2*sp.sin(t)}   # right-handed about +x
flux=sp.integrate(sp.simplify((E1[1]*y+E1[2]*Z).subs(circ)),(t,0,2*sp.pi))
cir=sp.integrate(sp.simplify((-B1[1]*Z+B1[2]*y).subs(circ)),(t,0,2*sp.pi))
assert sp.simplify(flux-g*lam/e0)==0 and sp.simplify(cir+mu0*g*lam*v)==0
assert sp.simplify(sp.diff(B1[2],y)-sp.diff(B1[1],Z))==0 and sp.simplify(sp.diff(B1[1],y)+sp.diff(B1[2],Z))==0
print("PASS q15D: transformation law, force covariance, flux=gamma*lambda/eps0, circulation=-mu0*gamma*lambda*v")
