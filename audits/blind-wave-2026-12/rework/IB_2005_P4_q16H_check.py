import sympy as sp, itertools as it
t,p,r=sp.symbols('t p r',positive=True)
n=[sp.sin(t)*sp.cos(p),sp.sin(t)*sp.sin(p),sp.cos(t)]
def I(f): return sp.simplify(sp.integrate(sp.integrate(sp.expand(f*sp.sin(t)),(p,0,2*sp.pi)),(t,0,sp.pi)))
d=lambda i,j:int(i==j)
for i,j in it.combinations_with_replacement(range(3),2): assert I(n[i]*n[j])==4*sp.pi/3*d(i,j)
for c in it.combinations_with_replacement(range(3),3): assert I(sp.prod([n[i] for i in c]))==0
for i,j,k,l in it.combinations_with_replacement(range(3),4):
    assert sp.simplify(I(n[i]*n[j]*n[k]*n[l])-4*sp.pi/15*(d(i,j)*d(k,l)+d(i,k)*d(j,l)+d(i,l)*d(j,k)))==0
print("a=4pi/3, rank 3 zero, b=4pi/15, all components: OK")
for m in (2,3,4): assert I(sp.expand((n[0]+sp.I*n[1])**m))==0
print("angular integral of (x1+i x2)^n zero, n=2,3,4: OK")
# delta, eps invariance under a generic rational rotation
R=sp.Matrix([[2,-1,2],[2,2,-1],[-1,2,2]])/3
assert R*R.T==sp.eye(3) and R.det()==1
E=lambda i,j,k:sp.LeviCivita(i,j,k)
for i,j,k in it.product(range(3),repeat=3):
    assert sum(R[i,a]*R[j,b]*R[k,c]*E(a,b,c) for a,b,c in it.product(range(3),repeat=3))==E(i,j,k)
print("delta, epsilon invariant: OK\nALL OK")
