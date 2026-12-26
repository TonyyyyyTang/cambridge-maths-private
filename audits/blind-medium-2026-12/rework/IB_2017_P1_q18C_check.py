import sympy as sp, numpy as np
h,z=sp.symbols('h z'); b1,b2,b3,a1,a2,a3=sp.symbols('b1:4 a1:4')
# 2-component general system: Taylor coefficients of f up to 2nd order, about y_n
f=sp.symbols('f0:2'); J=sp.Matrix(2,2,sp.symbols('J0:4'))
Hs=[sp.Matrix([[p,q],[q,r]]) for p,q,r in (sp.symbols('p0:3'),sp.symbols('q0:3'))]
f=sp.Matrix(f)
F=lambda d:f+J*d+sp.Matrix([(d.T*H*d)[0]/2 for H in Hs])
tr=lambda v:v.applyfunc(lambda e:sum(sp.expand(e).coeff(h,i)*h**i for i in range(3)))
k1=f;k2=tr(F(h*a1*k1));k3=tr(F(h*(a2*k1+a3*k2)))
num=(h*(b1*k1+b2*k2+b3*k3)).applyfunc(sp.expand)
ff=sp.Matrix([(f.T*H*f)[0] for H in Hs])
ex=h*f+h**2/2*J*f+h**3/6*(ff+J*J*f)
c3=a2+a3
C=[b1+b2+b3-1,b2*a1+b3*c3-sp.Rational(1,2),b2*a1**2+b3*c3**2-sp.Rational(1,3),b3*a3*a1-sp.Rational(1,6)]
D=(num-ex).applyfunc(sp.expand)
pred=h*C[0]*f+h**2*C[1]*J*f+h**3*(C[2]/2*ff+C[3]*J*J*f)
assert (D-pred).applyfunc(sp.expand)==sp.zeros(2,1); print('error up to h^3 = the four conditions times independent elementary differentials')
K2=z*0+ (1+a1*z); K3=1+a2*z+a3*z*K2
R=sp.expand(1+z*(b1+b2*K2+b3*K3)); print('R =',sp.collect(R,z))
for s in [dict(zip((b1,b2,b3,a1,a2,a3),map(sp.Rational,v))) for v in [('1/6','2/3','1/6','1/2','-1','2'),('1/4','0','3/4','1/3','0','2/3')]]:
    assert all(c.subs(s)==0 for c in C)
    r=R.subs(s); print(r,' R(-5/2)=',r.subs(z,-sp.Rational(5,2)))
    assert r.subs(z,-sp.Rational(5,2))==-sp.Rational(47,48)
    v=[float(s[x]) for x in (b1,b2,b3,a1,a2,a3)]
    def run(N):
        H=1/N;y=np.array([1.,.5]);g=lambda y:np.array([y[1],-np.sin(y[0])*y[1]])
        for _ in range(N):
            p=g(y);q=g(y+H*v[3]*p);w=g(y+H*(v[4]*p+v[5]*q));y=y+H*(v[0]*p+v[1]*q+v[2]*w)
        return y
    r=run(6400);print('observed order',np.log2(abs(run(50)-r).max()/abs(run(100)-r).max()))
