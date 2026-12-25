import sympy as sp, numpy as np
z1,z2,z3,z4,a,b,c,d=sp.symbols('z1:5 a b c d')
cr=lambda p,q,r,s:(s-p)*(q-r)/((s-r)*(q-p))
g=lambda z:(a*z+b)/(c*z+d)
assert sp.simplify(cr(*map(g,(z1,z2,z3,z4)))-cr(z1,z2,z3,z4))==0
assert sp.simplify(cr(z2,z1,z3,z4)+cr(z1,z2,z3,z4)-1)==0
rng=np.random.default_rng(1)
for _ in range(5000):
    t=np.sort(rng.uniform(0,2*np.pi,4))
    if min(np.diff(t).min(),2*np.pi-t[3]+t[0])<1e-2: continue
    z=(rng.normal()+1j*rng.normal())+rng.uniform(.2,3)*np.exp(1j*(t+rng.uniform(0,7)))
    l=cr(*z); m=cr(z[1],z[0],z[2],z[3])
    assert abs(l.imag)<1e-7*(1+abs(l)) and l.real<0 and m.real>1 and abs(abs(l)+1-abs(m))<1e-7*(1+abs(l))
    D=lambda i,j:abs(z[i-1]-z[j-1])
    assert abs(D(1,3)*D(2,4)-D(1,2)*D(3,4)-D(2,3)*D(4,1))<1e-9
    # (b) generic point off the circle gives a non-real value
    w=z.copy(); cen=0
    off=z[3]+0.3*(rng.normal()+1j*rng.normal())
    A=np.array([[2*(z[i]-z[0]).real,2*(z[i]-z[0]).imag] for i in(1,2)])
    C=np.linalg.solve(A,[abs(z[i])**2-abs(z[0])**2 for i in(1,2)]); C=C[0]+1j*C[1]
    if abs(abs(off-C)-abs(z[0]-C))>1e-2: assert abs(cr(z[0],z[1],z[2],off).imag)>1e-9
# the other common convention does not have the property asked for in (c)
alt=lambda p,q,r,s:(p-r)*(q-s)/((p-s)*(q-r))
z=np.exp(1j*np.array([0,1,2.5,4.]))
print("alternative convention at ordered points:",alt(*z).real,"(positive, so (c) would fail)")
print("all q14F checks passed")
