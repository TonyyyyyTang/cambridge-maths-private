import sympy as sp
x,t=sp.symbols('x theta',real=True); a,b,c=sp.symbols('a b c')
eta=lambda f:f.subs(x,-1)-2*f.subs(x,0)+f.subs(x,1)
e=lambda f:sp.diff(f,x,2).subs(x,0)-eta(f)
sol=sp.solve([sp.diff(p,x,2).subs(x,0)-(a*p.subs(x,-1)+b*p.subs(x,0)+c*p.subs(x,1)) for p in (sp.Integer(1)+0*x,x,x**2)],[a,b,c])
print(sol); assert sol=={a:1,b:-2,c:1}
Km,Kp=(1+t)**2,-(1-t)**2
for f in (x**3,x**4,x**5+2*x**3,sp.exp(x),sp.sin(2*x),x**7-x**6):
    g=sp.diff(f,x,3).subs(x,t)
    I=(sp.integrate(sp.expand(Km*g),(t,-1,0))+sp.integrate(sp.expand(Kp*g),(t,0,1)))/2
    assert abs(sp.N(I-e(f)))<1e-12,f
print("Peano formula verified on 6 functions")
C=(sp.integrate(Km,(t,-1,0))+sp.integrate(-Kp,(t,0,1)))/2; print("c =",C); assert C==sp.Rational(1,3)
# C^3 functions, f'''=clamp(x/d) (odd): f obtained by integrating three times from 0
for d in (sp.Rational(1,2),sp.Rational(1,10),sp.Rational(1,100),sp.Rational(1,1000)):
    f_in=x**4/(24*d)
    k=[sp.diff(f_in,x,j).subs(x,d) for j in range(3)]
    f1=(k[0]+k[1]*(x-d)+k[2]*(x-d)**2/2+(x-d)**3/6).subs(x,1)
    err=0-2*f1     # f even, f(0)=f''(0)=0, max|f'''|=1
    print("delta",d,"|e(f)| =",sp.N(abs(err),8)); assert sp.Rational(1,3)-d<=abs(err)<sp.Rational(1,3)
