import sympy as sp
x,y,z=X=sp.symbols('x y z',real=True); h,A,B,E=sp.symbols('hbar A B E')
R=sp.symbols('R',positive=True)   # stands for r; dR/dx_i = x_i/R, R^2 = x^2+y^2+z^2
D=lambda f,i:sp.diff(f,X[i])+sp.diff(f,R)*X[i]/R
def L(i,f):
    j,k=(i+1)%3,(i+2)%3
    return sp.expand(-sp.I*h*(X[j]*D(f,k)-X[k]*D(f,j)))
L2=lambda f:sp.expand(sum(L(i,L(i,f)) for i in range(3)))
F=sp.Function('F')(x,y,z)
for i in range(3):
    j,k=(i+1)%3,(i+2)%3
    assert sp.expand(L(i,L(j,F))-L(j,L(i,F))-sp.I*h*L(k,F))==0
    assert sp.expand(L2(L(i,F))-L(i,L2(F)))==0
    assert L(i,sp.Function('f')(R))==0
rr=x*x+y*y+z*z
phi=(A*z**2+B*y**2-rr)*sp.exp(-R)
strip=lambda f:sp.expand(sp.expand(f)*sp.exp(R))
print("e^r L_z phi =",sp.factor(strip(L(2,phi))))
p0=phi.subs(B,0)
res=strip(L2(p0)-E*p0); assert not res.has(R)
print("solutions with B=0:",sp.solve(sp.Poly(res,x,y,z).coeffs(),[A,E],dict=True))
Lp=lambda f:sp.expand(L(0,f)+sp.I*L(1,f)); Lm=lambda f:sp.expand(L(0,f)-sp.I*L(1,f))
f=phi.subs({A:3,B:0}); g=Lp(f)
assert sp.expand(L(2,g)-h*g)==0 and sp.expand(L2(g)-6*h**2*g)==0 and g!=0
assert sp.expand(Lm(Lp(F))-(L2(F)-L(2,L(2,F))-h*L(2,F)))==0
print("e^r L_+ phi =",sp.factor(strip(g)));print("all q16D checks passed")
