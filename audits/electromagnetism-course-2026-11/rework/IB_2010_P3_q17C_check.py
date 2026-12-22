import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True)
k,w,c,L1,L2=sp.symbols('k omega c L1 L2',positive=True)
X=(x,y,z)
def curl(F): return sp.Matrix([F[2].diff(y)-F[1].diff(z),F[0].diff(z)-F[2].diff(x),F[1].diff(x)-F[0].diff(y)])
def div(F): return sum(F[i].diff(X[i]) for i in range(3))
def residual(E,B): return [div(E),div(B),*(curl(E)+B.diff(t)),*(curl(B)-E.diff(t)/c**2)]
ph=sp.exp(sp.I*(k*z-w*t))
g2=w**2/c**2-k**2
br=1-w**2/(k**2*c**2)
def zero(e,f=None):
    if f is not None: e=sp.expand(e.doit()).subs(f.diff(y,2),-f.diff(x,2)-g2*f)
    return sp.simplify(sp.expand(e))==0
# 1. duality for a generic pair: residuals of (cB,-E/c) are combinations of those of (E,B)
E=sp.Matrix([sp.Function('E%d'%i)(x,y,z,t) for i in range(3)])
B=sp.Matrix([sp.Function('B%d'%i)(x,y,z,t) for i in range(3)])
r=residual(E,B); s=residual(c*B,-E/c)
expect=[c*r[1],-r[0]/c,*[c*q for q in r[5:8]],*[-q/c for q in r[2:5]]]
assert all(sp.simplify(a-b)==0 for a,b in zip(s,expect))
# 2. generic psi: all eight equations hold given Helmholtz; and gamma^2 is forced
f=sp.Function('f')(x,y)
eTM=sp.Matrix([f.diff(x),f.diff(y),sp.I*k*br*f]); bTM=w/(k*c**2)*sp.Matrix([-f.diff(y),f.diff(x),0])
eTE=w/k*sp.Matrix([f.diff(y),-f.diff(x),0]);     bTE=sp.Matrix([f.diff(x),f.diff(y),sp.I*k*br*f])
for e,b in ((eTM,bTM),(eTE,bTE)):
    assert all(zero(q/ph,f) for q in residual(e*ph,b*ph))
assert sp.simplify(div(eTM*ph)/ph-(f.diff(x,2)+f.diff(y,2)+g2*f))==0
assert not zero(div(eTM*ph)/ph)           # fails without the Helmholtz equation
# TE is the dual of TM: with psi=c*chi, (e,b)_TM = (c b_TE, -e_TE/c)
assert sp.simplify(eTM.subs(f,c*f).doit()-c*bTE)==sp.zeros(3,1)
assert sp.simplify(bTM.subs(f,c*f).doit()+eTE/c)==sp.zeros(3,1)
# 3. rectangular tube 0<x<L1, 0<y<L2: boundary conditions on real modes
m,n=2,3
kx,ky=m*sp.pi/L1,n*sp.pi/L2
psi=sp.sin(kx*x)*sp.sin(ky*y); chi=sp.cos(kx*x)*sp.cos(ky*y)
wv=c*sp.sqrt(k**2+kx**2+ky**2)
def modes(F,e,b): return (e.subs(f,F).doit().subs(w,wv),b.subs(f,F).doit().subs(w,wv))
for F,e0,b0 in ((psi,eTM,bTM),(chi,eTE,bTE)):
    e,b=modes(F,e0,b0); p=ph.subs(w,wv)
    assert all(sp.simplify(q/p)==0 for q in residual(e*p,b*p))
    for v in (0,L1):
        assert all(sp.simplify(q.subs(x,v))==0 for q in (e[1],e[2],b[0]))
    for v in (0,L2):
        assert all(sp.simplify(q.subs(y,v))==0 for q in (e[0],e[2],b[1]))
# wrong conditions are rejected: Neumann for TM, Dirichlet for TE
e,_=modes(chi,eTM,bTM); assert sp.simplify(e[2].subs(x,0))!=0
e,_=modes(psi,eTE,bTE); assert sp.simplify(e[1].subs(x,0))!=0
print("PASS: duality, TM and TE reductions, gamma^2=omega^2/c^2-k^2, Dirichlet/Neumann conditions")
