from sympy import *
x,y,z=symbols('x y z',real=True); h=symbols('hbar',positive=True)
p=lambda f,v:-I*h*diff(f,v)
Lx=lambda f:y*p(f,z)-z*p(f,y)
Ly=lambda f:z*p(f,x)-x*p(f,z)
Lz=lambda f:x*p(f,y)-y*p(f,x)
f=(x+I*y)*z
assert expand(Lx(f)+I*h*(x*y+I*y**2-I*z**2))==0
assert expand(Ly(f)+I*h*(z**2-x**2-I*x*y))==0
assert expand(Lx(Lx(f))-h**2*(x*z+4*I*y*z))==0
assert expand(Ly(Ly(f))-h**2*(4*x*z+I*y*z))==0
assert expand(Lz(f)-h*f)==0
L2=lambda f:Lx(Lx(f))+Ly(Ly(f))+Lz(Lz(f))
assert expand(L2(f)-6*h**2*f)==0
g=Function('g'); F=f*g(x**2+y**2+z**2)
assert simplify((L2(F)-6*h**2*F).doit())==0 and simplify((Lz(F)-h*F).doit())==0
assert expand(Lx(f)/f).subs({x:1,y:1,z:1}).simplify()!=expand(Lx(f)/f).subs({x:1,y:2,z:1}).simplify() # not an Lx eigenfunction
print("PASS L^2 eigenvalue 6 hbar^2, L_z eigenvalue hbar")
