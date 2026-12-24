import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True); k,w,c,a,b=sp.symbols('k omega c a b',positive=True); I=sp.I
# 1. Solve the four transverse Maxwell equations for general E_z, B_z derivatives
Ex,Ey,Bx,By,Ezx,Ezy,Bzx,Bzy=sp.symbols('Ex Ey Bx By Ezx Ezy Bzx Bzy')
s=sp.solve([Ezy-I*k*Ey-I*w*Bx, I*k*Ex-Ezx-I*w*By, Bzy-I*k*By+I*w/c**2*Ex, I*k*Bx-Bzx+I*w/c**2*Ey],[Ex,Ey,Bx,By],dict=True)[0]
g2=(w/c)**2-k**2
assert sp.simplify(s[Bx]-I/g2*(k*Bzx-w/c**2*Ezy))==0
assert sp.simplify(s[By]-I/g2*(k*Bzy+w/c**2*Ezx))==0
print('B_x (given) and B_y (derived) formulae: OK')
# 2. Full TE_mn fields satisfy all Maxwell equations and wall conditions
curl=lambda F:[sp.diff(F[2],y)-sp.diff(F[1],z),sp.diff(F[0],z)-sp.diff(F[2],x),sp.diff(F[1],x)-sp.diff(F[0],y)]
div=lambda F:sp.diff(F[0],x)+sp.diff(F[1],y)+sp.diff(F[2],z)
for m,n in [(1,0),(0,1),(1,1),(2,3)]:
    G2=sp.pi**2*(sp.Integer(m)**2/a**2+sp.Integer(n)**2/b**2); W=c*sp.sqrt(k**2+G2)
    ph=sp.exp(I*(k*z-W*t)); Bz=sp.cos(m*sp.pi*x/a)*sp.cos(n*sp.pi*y/b)*ph
    B=[I*k/G2*sp.diff(Bz,x),I*k/G2*sp.diff(Bz,y),Bz]
    E=[I*W/G2*sp.diff(Bz,y),-I*W/G2*sp.diff(Bz,x),sp.Integer(0)]
    r=[div(E),div(B)]+[p+sp.diff(q,t) for p,q in zip(curl(E),B)]+[p-sp.diff(q,t)/c**2 for p,q in zip(curl(B),E)]
    assert all(sp.simplify(u)==0 for u in r)
    for X in (0,a): assert all(sp.simplify(F.subs(x,X))==0 for F in (B[0],E[1]))
    for Y in (0,b): assert all(sp.simplify(F.subs(y,Y))==0 for F in (B[1],E[0]))
    # energy velocity = <S_z>/<u>, compared with group velocity
    cc=lambda F,H:sp.simplify(F*sp.conjugate(H))
    Sz=(cc(E[0],B[1])-cc(E[1],B[0]))/2              # times 1/mu0
    u=(sum(cc(F,F) for F in E)/c**2+sum(cc(F,F) for F in B))/4
    vals={a:sp.Integer(3),b:sp.Integer(2),c:1,k:sp.Rational(7,5)}
    integ=lambda f:sp.integrate(sp.integrate(sp.expand(sp.simplify(f.subs(vals))),(x,0,3)),(y,0,2))
    vg=sp.diff(W,k).subs(vals); assert abs(sp.N(integ(sp.re(Sz))/integ(u)-vg))<1e-10
    assert sp.simplify(sp.diff(W,k)*W/k-c**2)==0
    print((m,n),'Maxwell, walls, v_p v_g=c^2, energy velocity = v_g: OK')
# 3. independent numerical Neumann spectrum: lowest nonzero = (pi/a)^2 for a>=b
import numpy as np
N=60;A_,B_=3.,2.
def L(l):
    h=l/N;M=np.diag(np.full(N,2.))-np.diag(np.ones(N-1),1)-np.diag(np.ones(N-1),-1);M[0,0]=M[-1,-1]=1;return M/h**2
ev=np.sort(np.add.outer(np.linalg.eigvalsh(L(A_)),np.linalg.eigvalsh(L(B_))).ravel())
print('numerical cutoff^2 (c=1):',ev[1],'pi^2/a^2 =',np.pi**2/A_**2); assert abs(ev[1]*A_**2/np.pi**2-1)<1e-3
