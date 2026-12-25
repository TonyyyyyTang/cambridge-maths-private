import sympy as sp, random
random.seed(3); t=sp.symbols('t')
def J(l,k): return sp.Matrix(k,k,lambda i,j:l if i==j else int(j==i+1))
def test(blocks):
    n=sum(k for _,k in blocks); D=sp.diag(*[J(l,k) for l,k in blocks])
    while True:
        P=sp.Matrix(n,n,lambda i,j:random.randint(-2,2))
        if P.det()!=0: break
    A=P*D*P.inv(); I=sp.eye(n)
    ls=sorted({l for l,_ in blocks},key=str); c={l:max(k for m,k in blocks if m==l) for l in ls}; a={l:sum(k for m,k in blocks if m==l) for l in ls}
    ev=lambda p:sum((co*A**e[0] for e,co in sp.Poly(p,t).terms()),sp.zeros(n))
    m=sp.prod([(t-l)**c[l] for l in ls]); assert sp.simplify(ev(sp.expand(m)))==sp.zeros(n)
    p={l:sp.cancel(m/(t-l)**c[l]) for l in ls}
    # Bezout: q_l = truncated inverse of p_l mod (t-l)^{c_l}
    q={l:sp.invert(sp.Poly(p[l],t),sp.Poly((t-l)**c[l],t)).as_expr() if len(ls)>1 else sp.Integer(1) for l in ls}
    assert sp.expand(sum(q[l]*p[l] for l in ls)-1)==0
    pi={l:sp.simplify(ev(sp.expand(q[l]*p[l]))) for l in ls}
    assert sp.simplify(sum(pi.values(),sp.zeros(n))-I)==sp.zeros(n)
    B=[]
    for l in ls:
        K=((A-l*I)**c[l]).nullspace(); assert len(K)==a[l]==len(((A-l*I)**n).nullspace())
        for v in K:
            assert sp.simplify(pi[l]*v-v)==sp.zeros(n,1)
            assert all(sp.simplify(pi[k]*v)==sp.zeros(n,1) for k in ls if k!=l)
            assert sp.simplify((A-l*I)**c[l]*A*v)==sp.zeros(n,1)
        assert sp.simplify((A-l*I)**c[l]*pi[l])==sp.zeros(n); assert sp.simplify((A-l*I)**(c[l]-1)*pi[l])!=sp.zeros(n)
        B+=K
    assert sp.Matrix.hstack(*B).rank()==n
test([(2,2),(2,1),(-1,2)]); test([(0,3),(1,1),(3,2)]); test([(5,2),(5,2)]); test([(1,1),(2,1),(3,1)]); test([(sp.I,2),(-sp.I,1)])
print("projections, direct sum, dim V_j=a_j, exponent c_j exact: all OK")
