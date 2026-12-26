# n = e_x. Smooth static slab of charge/current, boosted with the full field tensor.
import sympy as sp
x,xp,tp=sp.symbols('x xp tp',real=True); v,L=sp.symbols('v L',positive=True); mu,eps=sp.symbols('mu eps',positive=True)
c=1/sp.sqrt(mu*eps); Ky,Kz,sig,e1,e2,b0,b1,b2,ex0=sp.symbols('Ky Kz sigma e1 e2 b0 b1 b2 ex0',real=True)
S=(1+sp.tanh(x/L))/2                       # smoothed step, S'=slab profile
E=sp.Matrix([ex0+sig/eps*S,e1,e2]); B=sp.Matrix([b0,b1+mu*Kz*S,b2-mu*Ky*S])
curl=lambda F,X:sp.Matrix([0,-F[2].diff(X),F[1].diff(X)])
assert sp.simplify(curl(B,x)-mu*sp.Matrix([0,Ky,Kz])*S.diff(x))==sp.zeros(3,1)
assert curl(E,x)==sp.zeros(3,1)
g=1/sp.sqrt(1-v**2/c**2)
F=sp.zeros(4)
for i in range(3): F[0,i+1]=-E[i]/c; F[i+1,0]=E[i]/c
F[1,2]=-B[2];F[2,1]=B[2];F[1,3]=B[1];F[3,1]=-B[1];F[2,3]=-B[0];F[3,2]=B[0]
Lam=sp.eye(4); Lam[0,0]=Lam[1,1]=g; Lam[0,1]=Lam[1,0]=-g*v/c
G=(Lam*F*Lam.T)
Ep=sp.Matrix([-c*G[0,i] for i in(1,2,3)]); Bp=sp.Matrix([-G[2,3],G[1,3],-G[1,2]])
sub={x:g*(xp+v*tp)}
Epf,Bpf=Ep.subs(sub),Bp.subs(sub)
# Faraday holds in Albert's frame
assert sp.simplify(curl(Epf,xp)+Bpf.diff(tp))==sp.zeros(3,1)
# K' by integrating Ampere-Maxwell source at fixed t'
Jp=(curl(Bpf,xp)-mu*eps*Epf.diff(tp))/mu
Sf=S.subs(sub)
for i,K in((1,Ky),(2,Kz)):
    ratio=sp.simplify(Jp[i]/Sf.diff(xp)); assert sp.simplify(ratio-K/g)==0   # so K'=K/gamma
s=sp.symbols('s')
jump=lambda M:M.applyfunc(lambda e:sp.simplify(e.subs(sp.tanh(x/L),1)-e.subs(sp.tanh(x/L),-1)))
jE,jB=jump(Ep),jump(Bp)
K=sp.Matrix([0,Ky,Kz]); n=sp.Matrix([1,0,0])
assert sp.simplify(jB[0])==0
tE=sp.Matrix([0,jE[1],jE[2]])
assert sp.simplify(tE-g*mu*v*K)==sp.zeros(3,1)
assert sp.simplify(tE-v*n.cross(jB))==sp.zeros(3,1)
assert sp.simplify(n.cross(jB)-g*mu*K)==sp.zeros(3,1)
print("[n.B']=0, [E'_tan]=gamma mu0 v K = v n x [B'], K'=K/gamma, Faraday in S': OK")
