import sympy as sp, random
random.seed(3)
def rnd(n,k): 
    while True:
        M=sp.Matrix(n,k,lambda i,j:random.randint(-3,3))
        if M.rank()==min(n,k): return M
n=4
def proj(W): return W*(W.T*W).inv()*W.T
for _ in range(12):
    # (c): general inner product handled by standard one; orthogonal / non-orthogonal pairs
    W1=rnd(n,random.randint(1,2)); T1=proj(W1)
    N=sp.Matrix.hstack(*W1.T.nullspace())
    W2=N[:,:random.randint(1,N.cols)] if random.random()<.5 else rnd(n,2)
    T2=proj(W2)
    assert T1.T==T1 and T1**2==T1 and T1.rank()==W1.cols and T1*W1==W1
    assert all((x.T*T1).is_zero_matrix for x in T1.nullspace())     # (a)
    assert (T2*T1).is_zero_matrix==(W1.T*W2).is_zero_matrix
    # (d): oblique projection
    P=rnd(n,n); D=sp.diag(1,1,0,0) if random.random()<.5 else sp.diag(1,0,0,0)
    F=P*D*P.inv(); I=sp.eye(n); G=F.T*F+(I-F).T*(I-F)
    assert F**2==F and G.is_positive_definite and G*F==F.T*G
    # (b): normal <=> symmetric for idempotents
    assert (F*F.T==F.T*F)==(F==F.T)
print("(a),(b),(c),(d) hold on random exact examples: OK")
# (b) all real 2x2 normal idempotents: normality (0,0) entry is b^2-c^2, so c=b (symmetric) or c=-b
a,b,c,d=sp.symbols('a b c d',real=True); F=sp.Matrix([[a,b],[c,d]])
assert sp.factor((F*F.T-F.T*F)[0,0])==(b-c)*(b+c)
H=F.subs(c,-b); eqs=list(H**2-H)+list(H*H.T-H.T*H)
sols=sp.solve(eqs,[a,b,d],dict=True)
assert sols and all(sp.simplify(q.get(b,b))==0 for q in sols if all(v.is_real is not False for v in q.values()))
print("(b) real 2x2 normal idempotents with c=-b:",sols,"-> real ones have b=0, so all are symmetric: OK")
