import sympy as sp
from sympy.vector import CoordSys3D,curl,divergence
N=CoordSys3D('N'); X=(N.x,N.y,N.z); t=sp.symbols('t'); e0,m0,k,w,E0,B0=sp.symbols('epsilon0 mu0 k omega E0 B0',positive=True)
# identity div(ExB)=B.curlE-E.curlB for generic fields
F=lambda s:[sp.Function(s+str(i))(*X,t) for i in range(3)]
v=lambda f:f[0]*N.i+f[1]*N.j+f[2]*N.k
E,B=v(F('E')),v(F('B'))
assert sp.expand((divergence(E.cross(B))-B.dot(curl(E))+E.dot(curl(B))).doit())==0
# Poynting for generic fields, J and dB/dt eliminated by Maxwell
Et=v([f.diff(t) for f in F('E')]); Bt=-curl(E); J=curl(B)/m0-e0*Et
assert sp.simplify(sp.expand((e0*E.dot(Et)+B.dot(Bt)/m0+divergence(E.cross(B))/m0+J.dot(E)).doit()))==0
c=1/sp.sqrt(e0*m0); ph=k*N.z-w*t; E=E0*sp.cos(ph)*N.i; B=B0*sp.cos(ph)*N.j
fa=(curl(E)+B0*sp.diff(sp.cos(ph),t)*N.j).dot(N.j); am=(curl(B)-e0*m0*E0*sp.diff(sp.cos(ph),t)*N.i).dot(N.i)
print('Faraday',sp.factor(fa.doit()),'| Ampere',sp.factor(am.doit()))
sub={E0:c*B0,w:c*k}
assert sp.simplify(fa.doit().subs(sub))==0==sp.simplify(am.doit().subs(sub)) and sp.simplify(divergence(E))==0==sp.simplify(divergence(B))
W=e0/2*E.dot(E)+B.dot(B)/2/m0; S=E.cross(B)/m0
Ws,Ss=sp.simplify(W.subs(sub)),sp.simplify(S.dot(N.k).subs(sub)); print('W',Ws,'Sz',Ss,'S-Wc',sp.simplify(Ss-Ws*c))
assert sp.simplify(Ss-Ws*c)==0 and sp.simplify(sp.diff(Ws,t)+sp.diff(Ss,N.z))==0
print('PASS')
