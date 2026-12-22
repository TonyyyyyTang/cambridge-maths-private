import sympy as sp
x,y=sp.symbols('x y',real=True); h,m,w,b,b2=sp.symbols('hbar m omega beta b2',positive=True)
F=sp.Function('F')(x,y); I=sp.I
X=lambda f:x*f; Y=lambda f:y*f
Px=lambda f:-I*h*sp.diff(f,x); Py=lambda f:-I*h*sp.diff(f,y)
def com(A,B,f=F): return sp.simplify(sp.expand(A(B(f))-B(A(f))))
ops=dict(x=X,y=Y,px=Px,py=Py)
for n1 in ops:
    for n2 in ops:
        e={('x','px'):1,('px','x'):-1,('y','py'):1,('py','y'):-1}.get((n1,n2),0)
        assert sp.simplify(com(ops[n1],ops[n2])-I*h*e*F)==0
assert sp.simplify(com(lambda f:x*x*f,Px)-2*I*h*x*F)==0
assert sp.simplify(com(X,lambda f:Px(Px(f)))-2*I*h*Px(F))==0
L=lambda f:x*Py(f)-y*Px(f)
H=lambda f:(Px(Px(f))+Py(Py(f)))/(2*m)+m*w**2/2*(x*x+y*y)*f
assert com(L,H)==0
assert com(L,lambda f:Px(Px(f))+Py(Py(f)))==0 and com(L,lambda f:(x*x+y*y)*f)==0
print("commutators and [L,H]=0: ok")
al=sp.sqrt(8*b**2/sp.pi); G=sp.exp(-b*(x*x+y*y)); p1,p2=al*x*G,al*y*G
J=lambda f:sp.integrate(sp.integrate(sp.expand(f),(x,-sp.oo,sp.oo)),(y,-sp.oo,sp.oo))
assert sp.simplify(J(p1**2)-1)==0 and sp.simplify(J(p2**2)-1)==0 and sp.simplify(J(p1*p2))==0
assert sp.simplify(L(p1)-I*h*p2)==0 and sp.simplify(L(p2)+I*h*p1)==0
M=sp.Matrix([[0,-I*h],[I*h,0]])
assert M.eigenvals()=={h:1,-h:1}
for s in (1,-1):
    P=(p1+s*I*p2)/sp.sqrt(2); Pc=(p1-s*I*p2)/sp.sqrt(2)
    assert sp.simplify(L(P)-s*h*P)==0 and sp.simplify(J(Pc*P)-1)==0
    # L-eigenvalue preserved by repeated action of H, for general beta (not an H-eigenstate)
    Q=P
    for _ in range(3):
        Q=sp.expand(H(Q)); assert sp.simplify(L(Q)-s*h*Q)==0
r=sp.simplify(H(p1+I*p2)/(p1+I*p2))
assert r.has(x) and sp.simplify(r.subs(b,m*w/(2*h))-2*h*w)==0
print("(psi1 +- i psi2)/sqrt2 normalised, L=+-hbar, H^n preserves it; H-eigenstate only for beta=m omega/2hbar: ok")
print("PASS IB_2014_P3_q16A")
