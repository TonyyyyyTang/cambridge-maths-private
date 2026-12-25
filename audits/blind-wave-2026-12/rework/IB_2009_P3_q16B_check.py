from sympy import *
x,y,g=symbols('x y g',real=True); h=symbols('hbar',positive=True)   # g = e*E
px=lambda f:-I*h*diff(f,x); py=lambda f:-I*h*diff(f,y)
H=lambda f:(px(px(f))+py(py(f)))/2+(x**2+y**2)*f/2
L=lambda f:x*py(f)-y*px(f)
Hp=lambda f:H(f)-g*x*f
Lp=lambda f:(x-g)*py(f)-y*px(f)
z=lambda e:simplify(expand(e))==0
F=Function('F')(x,y)
assert z(L(H(F))-H(L(F)))
assert z(L(Hp(F))-Hp(L(F))+I*h*g*y*F)
assert z(Lp(Hp(F))-Hp(Lp(F)))
p0=exp(-(x**2+y**2)/(2*h)); fx,fy=x*p0,y*p0
assert z(H(p0)-h*p0) and z(H(fx)-2*h*fx) and z(H(fy)-2*h*fy)
assert z(L(p0)) and z(L(fx)-I*h*fy) and z(L(fy)+I*h*fx)
s1,s2=fx+I*fy,fx-I*fy
for s,l in((s1,h),(s2,-h)):
    assert z(L(s)-l*s) and z(H(s)-2*h*s)
    t=s.subs(x,x-g)
    assert z(Hp(t)-(2*h-g**2/2)*t) and z(Lp(t)-l*t)
    assert not z(L(t)-l*t)
ip=integrate(integrate(expand((fx-I*fy)*s2),(x,-oo,oo)),(y,-oo,oo)); assert simplify(ip)==0
a,b=(x+I*y**2)*exp(-x**2-x*y-y**2),(y+I*x*y+1)*exp(-x**2-y**2+x)   # hermiticity, h=1, numerically
import numpy as np
X=np.linspace(-7,7,701);A,B=np.meshgrid(X,X,indexing='ij')
q=lambda f:lambdify((x,y),f.subs(h,1),'numpy')(A,B)
l=np.sum(np.conj(q(a))*q(L(b)));r=np.sum(np.conj(q(L(a)))*q(b)); assert abs(l-r)<1e-8*abs(l) and abs(l)>1
print("16B: all operator, eigenvalue, shift, orthogonality and hermiticity checks passed")
