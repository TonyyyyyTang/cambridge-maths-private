import sympy as sp, numpy as np
x,y=sp.symbols('x y',real=True)
F=sp.Matrix([x,x**3+y**3-3*x*y]); J=F.jacobian([x,y])
inv=sp.Matrix([[1,0],[(y-x**2)/(y**2-x),1/(3*(y**2-x))]])
assert (J*inv-sp.eye(2)).applyfunc(sp.simplify)==sp.zeros(2)
# singular points on C: resultant and exact solutions
p=sp.factor(F[1].subs(x,y**2)); print("on x=y^2:",p)
print("real roots:",sp.real_roots(sp.Poly(p,y)))
def roots(X,b,r):
    z=np.roots([1,0,-3*X,X**3]); z=z[abs(z.imag)<1e-9].real
    return z[abs(z-b)<r]
# unique local solution at regular points of C; finite-difference check of the inverse derivative
rng=np.random.default_rng(1); n=0
for a in rng.uniform(-3,1.55,400):
    z=np.roots([1,0,-3*a,a**3]); 
    for b in z[abs(z.imag)<1e-9].real:
        if abs(b*b-a)<.05: continue
        r=.02*min(1,abs(b*b-a)); 
        for X in np.linspace(a-r*r*.1,a+r*r*.1,5): assert len(roots(X,b,r))==1,(a,b)
        h=1e-5
        def inv_y(u,v):
            Y=b
            for _ in range(50): Y-=(u**3+Y**3-3*u*Y-v)/(3*Y*Y-3*u)
            return Y
        du=(inv_y(a+h,0)-inv_y(a-h,0))/(2*h); dv=(inv_y(a,h)-inv_y(a,-h))/(2*h)
        A=(b-a*a)/(b*b-a); B=1/(3*(b*b-a))
        assert abs(du-A)<1e-3*(1+abs(A)) and abs(dv-B)<1e-3*(1+abs(B)); n+=1
print("regular points tested:",n)
A,B=2**(2/3),2**(1/3)
print("near (0,0), x=1e-4: #y =",len(roots(1e-4,0,.1)),"; near second point x=A-1e-4, A+1e-4: #y =",len(roots(A-1e-4,B,.1)),len(roots(A+1e-4,B,.1)))
