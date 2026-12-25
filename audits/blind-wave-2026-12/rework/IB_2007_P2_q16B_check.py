import sympy as sp
X=sp.symbols('x y z',real=True); h=sp.symbols('hbar',positive=True); I=sp.I
f=sp.Function('f')(*X)
p=[lambda g,j=j:-I*h*sp.diff(g,X[j]) for j in range(3)]
eps=sp.LeviCivita
def L(i,g): return sum(eps(i,a,b)*X[a]*p[b](g) for a in range(3) for b in range(3))
z=lambda e: sp.simplify(sp.expand(e))==0
for i in range(3):
  for j in range(3):
    assert z(L(i,L(j,f))-L(j,L(i,f))-I*h*sum(eps(i,j,k)*L(k,f) for k in range(3)))
    assert z(L(i,p[j](f))-p[j](L(i,f))-I*h*sum(eps(i,j,k)*p[k](f) for k in range(3)))
r=sp.sqrt(sum(c**2 for c in X)); s=sp.symbols('s',positive=True)
for P in (sp.Function('P')(r), sp.exp(-r), 1/(1+r**2)):
  P=P.doit()
  assert all(sp.simplify(L(i,P).doit())==0 for i in range(3))
  if P.has(sp.Function('P')): continue
  F=[sp.diff(P,c) for c in X]
  assert sp.simplify(L(2,F[2]))==0
  for e in (1,-1):
    g=F[0]+e*I*F[1]; assert sp.simplify(L(2,g)-e*h*g)==0
G=sp.Function('G')(r)  # Phi_i = x_i G(r) in general
assert sp.simplify(L(2,X[2]*G).doit())==0
for e in (1,-1): assert sp.simplify((L(2,(X[0]+e*I*X[1])*G)-e*h*(X[0]+e*I*X[1])*G).doit())==0
print("all commutators [L_i,L_j],[L_i,p_j], L Psi0=0, eigenvalues 0,+hbar,-hbar: OK")
