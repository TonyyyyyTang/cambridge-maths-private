"""Audit check: Lorentz boost of orthogonal constant E, B (sheet 3 Q7)."""
import sympy as sp, random
c=sp.symbols('c',positive=True); v=sp.symbols('v',real=True)
E=sp.symbols('Ex Ey Ez',real=True); B=sp.symbols('Bx By Bz',real=True)
def F(E,B):
    Ex,Ey,Ez=[e/c for e in E]; Bx,By,Bz=B
    return sp.Matrix([[0,Ex,Ey,Ez],[-Ex,0,Bz,-By],[-Ey,-Bz,0,Bx],[-Ez,By,-Bx,0]])
g=1/sp.sqrt(1-v**2/c**2)
L=sp.Matrix([[g,-g*v/c,0,0],[-g*v/c,g,0,0],[0,0,1,0],[0,0,0,1]])
G=(L*F(E,B)*L.T).applyfunc(sp.simplify)
Ep=[sp.simplify(c*G[0,i]) for i in (1,2,3)]
Bp=[G[2,3],G[3,1],G[1,2]]
exp_E=[E[0],g*(E[1]-v*B[2]),g*(E[2]+v*B[1])]
exp_B=[B[0],g*(B[1]+v*E[2]/c**2),g*(B[2]-v*E[1]/c**2)]
assert all(sp.simplify(a-b)==0 for a,b in zip(Ep+Bp,exp_E+exp_B)); print('boost formulae ok')
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
assert sp.simplify(dot(Ep,Bp)-dot(E,B))==0
assert sp.simplify(dot(Ep,Ep)-c**2*dot(Bp,Bp)-dot(E,E)+c**2*dot(B,B))==0; print('invariants ok (x-boost)')
e,b=sp.symbols('e b',positive=True)
s={E[0]:0,E[1]:e,E[2]:0,B[0]:0,B[1]:0,B[2]:b}
Es=[x.subs(s) for x in exp_E]; Bs=[x.subs(s) for x in exp_B]
assert [Es[0],Es[2],Bs[0],Bs[1]]==[0]*4
for lab,vv,zero,left,val in (('A',c**2*b/e,Bs[2],Es[1],sp.sqrt(e**2-c**2*b**2)),('B',e/b,Es[1],Bs[2],sp.sqrt(b**2-e**2/c**2))):
    assert sp.simplify(zero.subs(v,vv))==0
    for _ in range(20):   # rational numeric check in the allowed regime
        C=sp.Rational(random.randint(1,9)); big=random.randint(10,40); sm=random.randint(0,9)
        sub={c:C,e:big*C,b:sm} if lab=='A' else {c:C,e:sm*C,b:big}
        assert abs((vv/c).subs(sub))<1
        assert sp.simplify((left.subs(v,vv)-val).subs(sub))==0
    print('case',lab,'ok: v =',vv,' surviving field =',val)
