import sympy as sp, itertools, random
from sympy.utilities.iterables import partitions
def parts(n): return [tuple(sorted(sum(([k]*v for k,v in p.items()),[]),reverse=True)) for p in partitions(n)]
# (a) every 3x3 Jordan type: (char,min) determines type
seen={}
for nev in (1,2,3):
  for mult in itertools.product(range(1,4),repeat=nev):
    if sum(mult)==3:
      for ty in itertools.product(*[parts(m) for m in mult]):
        key=(mult,tuple(p[0] for p in ty)); assert key not in seen; seen[key]=ty
print("(a) distinct (char,min) for all",len(seen),"3x3 Jordan types")
# (b)
b=[p for p in parts(5) if p[0]==2]; print("(b) types for eigenvalue 1:",b,"; for eigenvalue 2:",[p for p in parts(2) if p[0]==2]); assert len(b)==2
# (c) failure without invertibility, and no failure for J_k(lambda), lambda != 0
x=sp.symbols('x')
for k in (2,3):
  for N in range(1,6):
    for lam in (1,-1,sp.I,2):
      M=(lam*sp.eye(k)+sp.Matrix(k,k,lambda i,j:int(j==i+1)))**N
      assert not (M-lam**N*sp.eye(k)).applyfunc(sp.expand).is_zero_matrix
print("(c) powers of nontrivial Jordan blocks with nonzero eigenvalue are not diagonalisable: OK")
# (d)
R=sp.Matrix([[0,-1],[1,0]]); assert R.is_diagonalizable() and not R.is_diagonalizable(reals_only=True); print("(d) counterexample OK")
# (e) construct real conjugator from complex one
random.seed(4); done=0
while done<10:
    P0=sp.Matrix(3,3,lambda i,j:random.randint(-2,2))
    if P0.det()==0: continue
    A=sp.Matrix([[0,-1,0],[1,0,0],[0,0,random.randint(-2,2)]]); B=P0.inv()*A*P0
    Z=(sp.Rational(random.randint(1,3))+sp.I*random.randint(1,3))*sp.eye(3)+sp.I*random.randint(1,3)*A+A**2
    P=(Z*P0).applyfunc(sp.expand)
    if sp.expand(P.det())==0: continue
    X,Y=P.applyfunc(sp.re),P.applyfunc(sp.im)
    assert A*X==X*B and A*Y==Y*B
    s=next(s for s in range(5) if (X+s*Y).det()!=0); Q=X+s*Y
    assert Q.inv()*A*Q==B; done+=1
print("(e) real conjugator found within deg+1 values in",done,"cases")
