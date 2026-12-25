import itertools, random, math, sympy as sp
random.seed(1)
# M = Z/a + Z/b as a Z-module; phi given by images of generators e1,e2 lying in I.M, I=dZ.
X=sp.symbols('X')
def test_i(a,b,d):
    els=list(itertools.product(range(a),range(b))); cnt=0
    for _ in range(400):
        c=[[d*random.randrange(-6,7) for _ in range(2)] for _ in range(2)] # phi(e_i)=sum c_ij e_j
        if (a*c[0][1])%b or (b*c[1][0])%a: continue      # well defined
        phi=lambda m:((m[0]*c[0][0]+m[1]*c[1][0])%a,(m[0]*c[0][1]+m[1]*c[1][1])%b)
        p=sp.Poly((X*sp.eye(2)-sp.Matrix(c)).det(),X).all_coeffs()
        assert p[0]==1 and all(q%d==0 for q in p[1:])
        for m in els:
            m1=phi(m); m2=phi(m1)
            assert all((m2[i]+p[1]*m1[i]+p[2]*m[i])%(a,b)[i]==0 for i in(0,1))
        cnt+=1
    return cnt
print('(i) endomorphisms tested:',[test_i(*t) for t in((6,4,2),(12,18,3),(8,8,1),(5,25,5))])
# (ii) example M=Z/2, I=3Z, x=4
assert {(3*k*m)%2 for k in range(2) for m in range(2)}=={0,1} and (4-1)%3==0 and all(4*m%2==0 for m in(0,1))
# and in general: Z/a+Z/b with I=dZ, dM=M  => x exists with x=1 mod d, xM=0
for a in range(1,13):
  for b in range(1,13):
    for d in range(2,13):
      full=len({(d*i%a,d*j%b) for i in range(a) for j in range(b)})==a*b
      ex=any((1+d*k)%a==0 and (1+d*k)%b==0 for k in range(a*b))
      assert full==ex
# (iii) Jacobson radical criterion in Z/n
for n in range(2,121):
    P=sp.primefactors(n); J={r for r in range(n) if all(r%p==0 for p in P)}
    assert J=={r for r in range(n) if all(math.gcd(1-r*s,n)==1 for s in range(n))}
# remark: {rm'} need not be closed under +: R=Q[x,y], I=M=(x,y): x^2,y^2 in the set, x^2+y^2 irreducible over Q
x,y=sp.symbols('x y'); assert len(sp.factor_list(x**2+y**2)[1])==1 and sp.factor_list(x**2+y**2)[1][0][1]==1
# (iv) all endomorphisms of (Z/6)^2: surjective iff injective, and the X q(X) relation gives the inverse
n=6; c=0
for A in itertools.product(range(n),repeat=4):
    im={((A[0]*i+A[1]*j)%n,(A[2]*i+A[3]*j)%n) for i in range(n) for j in range(n)}
    if len(im)==n*n:
        c+=1; assert math.gcd(A[0]*A[3]-A[1]*A[2],n)==1
print('(iv) surjective endomorphisms of (Z/6)^2:',c,'all injective'); print('OK')
