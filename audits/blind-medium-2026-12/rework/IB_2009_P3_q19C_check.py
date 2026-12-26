from sympy import *
x,t=symbols('x t',real=True)
def L(f): return integrate(f,(x,0,2))-Rational(1,3)*(f.subs(x,0)+4*f.subs(x,1)+f.subs(x,2))
assert [L(x**j) for j in range(4)]==[0]*4
# kernel from the definition L_x[(x-t)_+^3], on each half
K1=integrate((x-t)**3,(x,t,2))-Rational(1,3)*(4*(1-t)**3+(2-t)**3)
K2=integrate((x-t)**3,(x,t,2))-Rational(1,3)*(2-t)**3
k1=t**3*(3*t-4)/12; k2=(2-t)**3*(2-3*t)/12
assert expand(K1-k1)==0 and expand(K2-k2)==0
assert all(k1.subs(t,Rational(i,200))<0 for i in range(1,201))
assert all(k2.subs(t,1+Rational(i,200))<0 for i in range(0,200))
assert integrate(k1,(t,0,1))+integrate(k2,(t,1,2))==-Rational(1,15)
# representation tested on functions outside the polynomials used above
for f in (exp(x),sin(3*x),x**7,1/(x+1)):
    g=diff(f,x,4).subs(x,t)
    r=Rational(1,6)*(Integral(k1*g,(t,0,1)).evalf(25)+Integral(k2*g,(t,1,2)).evalf(25))
    assert abs(r-L(f).evalf(25))<1e-18, f
assert abs(L(x**4))/24==Rational(1,90)
print("PASS: kernel, sign, integral -1/15, representation on 4 functions, rho=1/90 attained by x^4")
