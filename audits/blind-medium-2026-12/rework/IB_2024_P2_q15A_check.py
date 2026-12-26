import sympy as sp
x,y=sp.symbols('x y',real=True); hb,m,w,be,r=sp.symbols('hbar m omega beta r',positive=True); th,t=sp.symbols('theta t',real=True)
f=sp.Function('f')(x,y); I=sp.I
px=lambda g:-I*hb*sp.diff(g,x); py=lambda g:-I*hb*sp.diff(g,y)
X=lambda g:x*g
com=lambda A,B:sp.simplify(sp.expand(A(B(f))-B(A(f))))
assert sp.simplify(com(X,px)-I*hb*f)==0
assert sp.simplify(com(X,lambda g:px(px(g)))-2*I*hb*px(f))==0
assert sp.simplify(com(lambda g:x*x*g,px)-2*I*hb*x*f)==0
L=lambda g:x*py(g)-y*px(g)
H=lambda g:(px(px(g))+py(py(g)))/(2*m)+m*w**2/2*(x**2+y**2)*g
assert com(L,H)==0; print('commutators ok, [L,H]=0')
b0=m*w/(2*hb); psi=(x+I*y)*sp.exp(-b0*(x*x+y*y)); ps=(x-I*y)*sp.exp(-b0*(x*x+y*y))
for g,s in((psi,1),(ps,-1)):
    assert sp.simplify(L(g)-s*hb*g)==0; assert sp.simplify(H(g)/g)==2*hb*w
print('L psi=+hbar psi, L psi*=-hbar psi*, E=2 hbar omega with beta=m omega/2hbar')
A=2*be/sp.sqrt(sp.pi)
E=sp.exp(-I*2*w*t); S=E*A*r*sp.exp(-be*r*r)*(sp.sqrt(5)/3*sp.exp(I*th)+sp.Rational(2,3)*sp.exp(-I*th))
integ=lambda g:sp.simplify(sp.integrate(sp.integrate(sp.expand(sp.expand(g)*r),(th,0,2*sp.pi)),(r,0,sp.oo)))
n=integ(sp.expand(sp.conjugate(S)*S)); ex=integ(sp.expand(sp.conjugate(S)*(-I*hb)*sp.diff(S,th))); print('norm',n,'<L>',ex)
assert n==1 and sp.simplify(ex-hb/9)==0
