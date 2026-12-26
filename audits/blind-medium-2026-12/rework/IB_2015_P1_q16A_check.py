import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True); E0,k,c,q,m=sp.symbols('E0 k c q m',positive=True); w=c*k
X=(x,y,z)
curl=lambda F:sp.Matrix([sp.diff(F[2],y)-sp.diff(F[1],z),sp.diff(F[0],z)-sp.diff(F[2],x),sp.diff(F[1],x)-sp.diff(F[0],y)])
div=lambda F:sum(sp.diff(F[i],X[i]) for i in range(3))
zero=lambda M:all(sp.simplify(sp.expand_trig(e))==0 for e in M)
def maxwell(E,B): return zero([div(E),div(B)]) and zero(curl(E)+B.diff(t)) and zero(curl(B)-E.diff(t)/c**2)
# general plane wave, k=(k1,k2,k3), E0 perpendicular to k
k1,k2,k3,a1,a2=sp.symbols('k1 k2 k3 a1 a2',real=True)
K=sp.Matrix([k1,k2,k3]); e=sp.Matrix([a1,a2,-(k1*a1+k2*a2)/k3]); W=c*sp.sqrt(K.dot(K))
ph=W*t-K.dot(sp.Matrix(X))
assert maxwell(e*sp.cos(ph),K.cross(e)/W*sp.cos(ph)); print('general plane wave satisfies Maxwell')
Ei=sp.Matrix([E0*sp.cos(w*t+k*z),0,0]);Bi=sp.Matrix([0,-E0/c*sp.cos(w*t+k*z),0])
Er=sp.Matrix([-E0*sp.cos(w*t-k*z),0,0]);Br=sp.Matrix([0,-E0/c*sp.cos(w*t-k*z),0])
E=sp.Matrix([-2*E0*sp.sin(w*t)*sp.sin(k*z),0,0]);B=sp.Matrix([0,-2*E0/c*sp.cos(w*t)*sp.cos(k*z),0])
assert maxwell(Ei,Bi) and maxwell(Er,Br) and maxwell(E,B)
assert zero(E-Ei-Er) and zero(B-Bi-Br)
assert E.subs(z,0)==sp.zeros(3,1) and B[2]==0; print('incident, reflected, total: Maxwell + BCs ok')
v=sp.Matrix([c/2,0,0]); s={t:sp.pi/(4*w),z:sp.pi/(4*k)}
F=sp.simplify(q*(E.subs(s)+v.cross(B.subs(s)))); print('F=',F.T,'unit',sp.simplify(F/F.norm()).T,'|a|=',sp.simplify(F.norm()/m))
assert zero(F/F.norm()-sp.Matrix([-2,0,-1])/sp.sqrt(5)) and sp.simplify(F.norm()/m-sp.sqrt(5)*q*E0/(2*m))==0
# relativistic: solve d(gamma m v)/dt=F for vdot
a=sp.Matrix(sp.symbols('ax ay az')); V=sp.Matrix(sp.symbols('v1:4'))
P=m*V/sp.sqrt(1-V.dot(V)/c**2); J=P.jacobian(V).subs(dict(zip(V,v)))
ar=sp.simplify(J.LUsolve(F)); print('relativistic a=',ar.T,'|a|=',sp.simplify(ar.norm()))
assert sp.simplify(ar.norm()-sp.sqrt(39)*q*E0/(8*m))==0
print('ALL PASSED')
