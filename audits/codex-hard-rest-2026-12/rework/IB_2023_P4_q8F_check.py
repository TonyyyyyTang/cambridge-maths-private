import sympy as sp, random
def phi(b):
    b=sp.Matrix(b); bi=b.inv(); cols=[]
    for i in range(2):
        for j in range(2):
            E=sp.zeros(2); E[i,j]=1
            M=bi*E*b; cols.append([M[0,0],M[0,1],M[1,0],M[1,1]])
    return sp.Matrix(cols).T
def blocks(M):
    """multiset (eigenvalue, block size) from ranks of (M-ev)^k"""
    out=[]
    for ev in M.eigenvals():
        n=M.shape[0]; rk=[n]+[((M-ev*sp.eye(n))**k).applyfunc(sp.simplify).rank() for k in range(1,n+2)]
        for k in range(1,n+1):
            out+=[(sp.simplify(ev),k)]*(rk[k-1]-2*rk[k]+rk[k+1])
    return sorted(out,key=str)
R=sp.Rational; I=sp.I
S=lambda L: sorted([(sp.simplify(a),b) for a,b in L],key=str)
cases=[([[3,0],[0,3]],[(1,1)]*4),
 ([[2,0],[0,5]],[(1,1),(1,1),(R(2,5),1),(R(5,2),1)]),
 ([[2,0],[0,-2]],[(1,1),(1,1),(-1,1),(-1,1)]),
 ([[1,0],[0,I]],[(1,1),(1,1),(I,1),(-I,1)]),
 ([[7,1],[0,7]],[(1,3),(1,1)]), ([[I,1],[0,I]],[(1,3),(1,1)])]
P=sp.Matrix([[1,2],[3,7]])
for b,exp in cases:
    got=blocks(phi(b)); assert got==S(exp),(b,got)
    bc=P.inv()*sp.Matrix(b)*P
    assert (phi(bc)-phi(P)*phi(b)*phi(P).inv()).applyfunc(sp.expand)==sp.zeros(4)
    print(b,'->',got)
# explicit Jordan chain for beta=lam I+E12
lam=sp.symbols('lam',nonzero=True)
M=(phi([[lam,1],[0,lam]])-sp.eye(4)).applyfunc(sp.simplify)
v=sp.Matrix([0,0,1,0]); assert (M**2*v).applyfunc(sp.simplify)==sp.Matrix([0,-2/lam**2,0,0]); assert (M**3).applyfunc(sp.simplify)==sp.zeros(4)
print("conjugacy phi_{P^-1 b P}=phi_P phi_b phi_P^-1 OK; symbolic chain OK")
