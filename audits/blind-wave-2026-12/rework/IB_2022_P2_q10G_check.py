import sympy as sp, numpy as np, itertools
x,y,z=v=sp.symbols('x y z',real=True)
F=sp.Matrix([x+y+z,x*y+y*z+z*x,x*y*z]); D=F.jacobian(v)
print("det DF =",sp.factor(D.det())); assert sp.expand(D.det()-(x-y)*(y-z)*(x-z))==0
Ff=lambda p:np.array([sum(p),p[0]*p[1]+p[1]*p[2]+p[2]*p[0],p[0]*p[1]*p[2]])
# non-injective arbitrarily near points of C
for p in ([1.,1.,3.],[2.,2.,2.],[5.,0.,0.],[4.,1.,4.]):
    p=np.array(p); i,j=next((i,j) for i,j in itertools.combinations(range(3),2) if p[i]==p[j])
    for e in (1e-1,1e-3):
        a=p.copy();b=p.copy();a[i]+=e;b[j]+=e
        assert not np.array_equal(a,b) and np.allclose(Ff(a),Ff(b),atol=1e-12)
# six components: segments within an order chamber avoid C; different chambers are separated by a sign
rng=np.random.default_rng(2); d=lambda p:np.array([p[0]-p[1],p[1]-p[2],p[0]-p[2]])
sg=set()
for _ in range(20000):
    a,b=rng.normal(size=(2,3)); sg.add(tuple(np.sign(d(a))))
    if (np.sign(d(a))==np.sign(d(b))).all():
        for t in np.linspace(0,1,9): assert (d((1-t)*a+t*b)!=0).all()
print("sign patterns:",len(sg)); assert len(sg)==6
print("OK")
