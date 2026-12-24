import sympy as sp, random, itertools
random.seed(3);cnt=0
for t in range(60):
    n=random.randint(1,5);m=random.randint(1,n)
    M=sp.Matrix(m,n,lambda i,j:random.choice([0,0,0,1,-1,2,sp.I]))
    assert M.rank()==M.T.rank()
    if M.rank()<m: continue
    cnt+=1
    # Hall condition
    S=[{j for j in range(n) if M[i,j]!=0} for i in range(m)]
    for k in range(1,m+1):
        for A in itertools.combinations(range(m),k): assert len(set().union(*[S[i] for i in A]))>=k
    for Bs in itertools.combinations(range(n),m):
        if M[:,list(Bs)].det()==0: continue
        fs=[p for p in itertools.permutations(Bs) if all(p[i] in S[i] for i in range(m))]
        assert fs
        rows=[M.row(i) for i in range(m)]+[sp.eye(n).row(j) for j in range(n) if j not in Bs]
        assert sp.Matrix.vstack(*rows).rank()==n
print("tested",cnt,"independent families: Hall, subset B, SDR inside B, exchanged basis all ok")
# necessity of choosing f well: arbitrary SDR may fail
M=sp.Matrix([[1,1,0],[1,1,1]]);print("f=(1,2) is an SDR for (1,1,0),(1,1,1) but rank with e3 =",sp.Matrix.vstack(M,sp.Matrix([[0,0,1]])).rank())
