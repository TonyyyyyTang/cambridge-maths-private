import sympy as sp
u,v=sp.symbols('u v',real=True)
def curv(G):
    X=[u,v]; g=sp.diag(1,G); gi=g.inv()
    C=[[[sum(gi[i,l]*(g[l,j].diff(X[k])+g[l,k].diff(X[j])-g[j,k].diff(X[l])) for l in range(2))/2 for k in range(2)] for j in range(2)] for i in range(2)]
    R=lambda i,j,k,l: C[i][l][j].diff(X[k])-C[i][k][j].diff(X[l])+sum(C[i][k][n]*C[n][l][j]-C[i][l][n]*C[n][k][j] for n in range(2))
    return C,sp.simplify(R(0,1,0,1)/G)   # R_{uvuv}/det g
w=sp.Function('w',positive=True)(u,v)
C,K=curv(w**2)
assert sp.simplify(K+w.diff(u,2)/w)==0; print('K = -(sqrt G)_uu/sqrt G from the Riemann tensor: ok')
assert sp.simplify(C[0][1][1]+(w**2).diff(u)/2)==0; print('Gamma^u_vv = -G_u/2: ok')
a,b=[sp.Function(n)(v) for n in 'ab']
G=(a*u+b)**2
assert curv(G)[1]==0
print('flat family (a(v)u+b(v))^2; G_u at u=0:',sp.factor(G.diff(u).subs(u,0)),'; G(0,v)=',G.subs(u,0))
# necessity of v being arc length on u=0
G2=sp.exp(2*v); C2,K2=curv(G2)
print('G=e^{2v}: K=',K2,' G_u=',G2.diff(u),' (u=0 still geodesic after unit-speed reparametrisation, yet G!=1)')
# necessity of geodesic: polar coordinates shifted
print('G=(1+u)^2: K=',curv((1+u)**2)[1],' G(0,v)=1, G_u(0,v)=',((1+u)**2).diff(u).subs(u,0),' (circle, not geodesic)')
