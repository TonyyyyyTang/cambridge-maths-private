import sympy as sp
x,y,z,t=X=sp.symbols('x y z t',real=True); k,c,mu,A,al=sp.symbols('k c mu0 A alpha',positive=True)
def curl(F): return sp.Matrix([sp.diff(F[2],y)-sp.diff(F[1],z),sp.diff(F[0],z)-sp.diff(F[2],x),sp.diff(F[1],x)-sp.diff(F[0],y)])
div=lambda F:sum(sp.diff(F[i],X[i]) for i in range(3)); Z=sp.zeros(3,1)
def ok(E,B): return all(sp.simplify(q)==sp.zeros(*q.shape) for q in (curl(E)+B.diff(t),curl(B)-E.diff(t)/c**2,sp.Matrix([div(E)]),sp.Matrix([div(B)])))
# generic k, complex polarisation orthogonal to k (complex fields; equations are linear and real)
K=sp.Matrix([1,2,2]); w=3*c; P=sp.Matrix([2,-1,0])+sp.I*sp.Matrix([0,1,-1]); assert K.dot(P)==0
ph=sp.exp(sp.I*(w*t-K.dot(sp.Matrix([x,y,z])))); assert ok(P*ph,K.cross(P)/w*ph)
# conductor problem, E0=A e^{i alpha}
w=c*k; a=w*t+al
E=sp.Matrix([A*sp.cos(a+k*z)-A*sp.cos(a-k*z),0,0]); B=sp.Matrix([0,-A/c*(sp.cos(a+k*z)+sp.cos(a-k*z)),0])
assert ok(E,B)
n=sp.Matrix([0,0,1]); assert E.subs(z,0)==Z and B[2]==0 and E[2]==0
j=n.cross(B.subs(z,0))/mu; assert sp.simplify(j-sp.Matrix([2*A/(mu*c)*sp.cos(a),0,0]))==Z
# incident part alone moves towards the conductor: Poynting vector z-component negative
Pz=sp.Matrix([A,0,0]).cross(sp.Matrix([0,-A/c,0]))[2]; assert Pz.is_negative
print("PASS q17G: Maxwell for generic plane wave and total field; E_t=0, sigma=0, j=+2E0/(mu0 c)cos x-hat")
