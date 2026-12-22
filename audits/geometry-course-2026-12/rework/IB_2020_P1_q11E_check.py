"""Blind audit check, IB/2020/P1/q11E (Claude Opus 5.6 auditor, 2026-12-22)."""
import sympy as sp, math
x,z,a,b,p,q,S = sp.symbols('x z a b p q S', real=True)
F = (x**2-1)**2+(z**2-1)**2
Fx,Fz = sp.diff(F,x),sp.diff(F,z)
crit = sp.solve([Fx,Fz],[x,z])
print("critical values of F:", sorted({F.subs({x:u,z:v}) for u,v in crit}), "(5 is not one)")
# inflection numerator
N = sp.expand(sp.diff(F,x,2)*Fz**2-2*sp.diff(F,x,z)*Fx*Fz+sp.diff(F,z,2)*Fx**2)
G = (3*a-1)*b*(b-1)**2+(3*b-1)*a*(a-1)**2
assert sp.expand(N-64*G.subs({a:x**2,b:z**2})) == 0
# On p^2+q^2=5, with S=p+q, pq=(S^2-5)/2: 2G = S^3+15S^2+15S-55
g = sp.expand(G.subs({a:p+1,b:q+1}))
cub = lambda s: s**3+15*s**2+15*s-55
assert sp.rem(sp.expand(2*g-cub(p+q)), p**2+q**2-5, p) == 0
P = sp.Poly(cub(S),S)
print("cubic roots:", [sp.N(r,8) for r in P.nroots()])
assert P.count_roots(1,4) == 1 and P.count_roots(1,3) == 1  # 3 < sqrt(10) < 4
s0 = [r for r in P.nroots(n=30) if 1<r<4][0]
p0 = (s0-sp.sqrt(10-s0**2))/2; q0 = s0-p0
xi,zi = sp.sqrt(1+p0),sp.sqrt(1+q0)
print("inflections (+-x,+-z) and swapped:", sp.N(xi,8), sp.N(zi,8), " F =", sp.N(F.subs({x:xi,z:zi}),12))
# Gauss curvature from the first and second fundamental forms of z=h(r)
r,t = sp.symbols('r t', positive=True)
h = sp.Function('h')(r)
X = sp.Matrix([r*sp.cos(t),r*sp.sin(t),h])
Xr,Xt = X.diff(r),X.diff(t); n = Xr.cross(Xt)
E_,F_,G_ = Xr.dot(Xr),Xr.dot(Xt),Xt.dot(Xt)
L,M,NN = X.diff(r,2).dot(n),X.diff(r,t).dot(n),X.diff(t,2).dot(n)
K = sp.simplify((L*NN-M**2)/(E_*G_-F_**2)**2)
h1,h2 = h.diff(r),h.diff(r,2)
assert sp.simplify(K-h1*h2/(r*(1+h1**2)**2)) == 0
hh = sp.sqrt(1+sp.sqrt(5-(r**2-1)**2))
KK = hh.diff(r)*hh.diff(r,2)/(r*(1+hh.diff(r)**2)**2)
closed = ((a-1)*G/(a*(a-1)**2+b*(b-1)**2)**2)
for v in (0.2,0.5,0.9,1.3,1.75):
    assert abs(sp.N(KK.subs(r,v),30)-sp.N(closed.subs({a:sp.Float(v,30)**2,b:sp.N(hh.subs(r,v)**2,30)}),30))<1e-12
print("K(r=1) =", sp.simplify(KK.subs(r,1)), "; K at pole =", sp.limit(KK,r,0), closed.subs({a:0,b:3}))
print("h''(0+) =", sp.limit(hh.diff(r,2),r,0), "; K at inflection r =", sp.N(KK.subs(r,xi),5))
print("K on r=sqrt3,z=0:", closed.subs({a:3,b:0}), "; K at z=1,r^2=1+sqrt5:", sp.simplify(closed.subs({a:1+sp.sqrt(5),b:1})))
# sign pattern of K along the first-quadrant arc
seq=[]; ph0=math.atan2(2,-1); ph1=math.atan2(-1,2)
for i in range(20001):
    ph=ph0+(ph1-ph0)*i/20000
    aa,bb=1+math.sqrt(5)*math.cos(ph),1+math.sqrt(5)*math.sin(ph)
    k=(aa-1)*((3*aa-1)*bb*(bb-1)**2+(3*bb-1)*aa*(aa-1)**2)
    sg='+' if k>0 else '-'
    if not seq or seq[-1][0]!=sg: seq.append((sg,round(math.sqrt(max(aa,0)),4)))
print("sign of K, with r where each run starts:", seq)
