import sympy as sp, random
x,y,z,h,k,l=sp.symbols('x y z h k l',real=True)
f=sp.Matrix([x-y-z,x**2+y**2+z**2,x*y*z]); X=sp.Matrix([x,y,z]); H=sp.Matrix([h,k,l])
J=sp.Matrix([[1,-1,-1],[2*x,2*y,2*z],[y*z,x*z,x*y]])
assert sp.simplify(f.jacobian(X)-J)==sp.zeros(3,3)
rem=(f.subs({x:x+h,y:y+k,z:z+l},simultaneous=True)-f-J*H).expand()
assert (rem-sp.Matrix([0,h**2+k**2+l**2,x*k*l+y*h*l+z*h*k+h*k*l])).expand()==sp.zeros(3,1)
assert sp.expand(J.det()-2*(x+y)*(x+z)*(y-z))==0
random.seed(3)
g=lambda a:f.subs(dict(zip((x,y,z),a)))
for a in [(1,2,3),(2,1,-1),(0,1,2)]:   # invertible: Newton recovers the nearby preimage
    a=sp.Matrix(a); assert J.subs(dict(zip(X,a))).det()!=0
    t=a+sp.Matrix([sp.Float(random.uniform(-.01,.01),40) for _ in range(3)]); b=g(t); p=a.evalf(40)
    for _ in range(8): p=p-J.subs(dict(zip(X,p))).LUsolve(g(p)-b)
    assert (p-t).norm()<1e-25
for a in [(1,-1,5),(1,5,-1),(3,2,2),(0,0,0)]:
    assert J.subs(dict(zip((x,y,z),a))).det()==0
print("PASS: Jacobian, exact remainder, det = 2(x+y)(x+z)(y-z), local inversion at sample points")
