from sympy import *
x,y,z,t,r=symbols('x y z t r',real=True); X=(x,y,z)
curl=lambda F:[diff(F[2],y)-diff(F[1],z),diff(F[0],z)-diff(F[2],x),diff(F[1],x)-diff(F[0],y)]
adv=lambda a,F:[sum(a[i]*diff(f,X[i]) for i in range(3)) for f in F]
U=[Function(n)(x,y,z,t) for n in 'uvw']; W=curl(U); div=sum(diff(U[i],X[i]) for i in range(3))
lhs=curl(adv(U,U)); a=adv(U,W); b=adv(W,U)
assert all(expand(lhs[i]-(a[i]-b[i]+W[i]*div))==0 for i in range(3)); print("curl((u.grad)u) = (u.grad)w-(w.grad)u+w div u, generic 3D field: ok")
psi=Function('psi')(x,y,t); V=[diff(psi,y),-diff(psi,x),Integer(0)]; Wz=curl(V)
assert Wz[0]==Wz[1]==0 and simplify(Wz[2]+diff(psi,x,2)+diff(psi,y,2))==0 and all(simplify(e)==0 for e in adv(Wz,V)); print("planar flow: w=-lap psi e_z, (w.grad)u=0: ok")
lap=lambda f:diff(f,x,2)+diff(f,y,2); J=lambda f,g:diff(f,y)*diff(g,x)-diff(f,x)*diff(g,y)
C=Rational(5,4); st=log(C*cosh(y)+Rational(3,4)*cos(x))   # Stuart vortices, a genuine steady flow
assert simplify(lap(st)-exp(-2*st))==0 and simplify(J(st,lap(st)))==0; print("Stuart vortices: lap psi=exp(-2psi) and u.grad w=0: ok")
bad=x**2*y+y**3; assert simplify(J(bad,lap(bad)))!=0; print("non-steady psi=x^2y+y^3: u.grad w =",factor(J(bad,-lap(bad))),"(nonzero, lap psi=8y not a function of psi)")
# two disjoint circular eddies: steady, but same psi with different lap psi
g=lambda A:lambda s:A*(1-s)**4       # s=rho^2<1, zero outside; C^3
s=x**2+y**2
def val(A,s0): return lap(g(A)(s)).subs({x:sqrt(s0),y:0})
assert simplify(J(g(1)(s),lap(g(1)(s))))==0
s2=1-(Rational(1,2)**Rational(1,1))  # (1-s2)^4=1/16
s1=1-(Rational(1,8))**Rational(1,4)  # 1/2*(1-s1)^4=1/16
print("eddies A=1, A=1/2 at psi=1/16: lap psi =",N(val(1,s2)),N(val(Rational(1,2),s1)),"-> f only regional")
assert abs(N(val(1,s2)-val(Rational(1,2),s1)))>.1
