import sympy as sp
x,y=sp.symbols('x y')
S=lambda f: sp.expand(x**2*sp.diff(f,x,2)+y**2*sp.diff(f,y,2))
tr={}
for n in range(0,8):
    mons=[(i,j) for i in range(n+1) for j in range(n+1-i)]
    N=len(mons); assert N==(n+1)*(n+2)//2
    M=sp.zeros(N,N)
    for k,(i,j) in enumerate(mons):
        for (p,q),co in sp.Poly(S(x**i*y**j),x,y).terms():
            if co!=0: M[mons.index((p,q)),k]=co
    kerm=[m for m in mons if m in((0,0),(1,0),(0,1),(1,1))]
    imm=[m for m in mons if max(m)>=2]
    ns=M.nullspace(); assert len(ns)==len(kerm)=={0:1,1:3}.get(n,4)
    for v in ns:
        assert all(v[k]==0 for k,m in enumerate(mons) if m not in kerm)
    assert M.rank()==len(imm)
    assert all(M[k,l]==0 for k,m in enumerate(mons) if m not in imm for l in range(N))
    tr[n]=M.trace(); assert tr[n]==4*sp.binomial(n+2,4)
    print(n,'dim',N,'ker',len(ns),'rank',M.rank(),'trace',tr[n])
assert [tr[n] for n in(1,2,3,4)]==[0,4,20,60]
print("PASS: dimension, kernel, image, traces 0,4,20,60")
