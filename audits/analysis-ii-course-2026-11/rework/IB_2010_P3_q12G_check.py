import sympy as sp, numpy as np
# D_jG = D_jF - D_nF (j<n), D_nG = D_nF, for non-special F
for N in (2,3,4):
    y=sp.symbols(f'y1:{N+1}'); X=sp.symbols(f'x1:{N+1}')
    F=sp.sin(X[0]*X[-1])+sum((k+1)*X[k]**2 for k in range(N))+sp.exp(X[0]-2*X[-1])
    sub=dict(zip(X,list(y[:-1])+[y[-1]-sum(y[:-1])]))
    G=F.subs(sub,simultaneous=True)
    for j in range(N):
        e=sp.diff(F,X[j])-(sp.diff(F,X[-1]) if j<N-1 else 0)
        assert sp.simplify(sp.diff(G,y[j])-e.subs(sub,simultaneous=True))==0
    # special F=h(sum): partials equal, G depends on y_n only, h(t)=F(0,..,0,t)
    S=sum(X); F2=sp.expand(S**3)+sp.sin(S)
    assert all(sp.simplify(sp.diff(F2,X[j])-sp.diff(F2,X[0]))==0 for j in range(N))
    G2=F2.subs(sub,simultaneous=True)
    assert all(sp.simplify(sp.diff(G2,y[j]))==0 for j in range(N-1))
    tt=sp.Symbol('t'); h=F2.subs({**{X[j]:0 for j in range(N-1)},X[-1]:tt},simultaneous=True)
    assert sp.simplify(h.subs(tt,S)-F2)==0
# chain rule: remainder/|k| -> 0 for nonlinear g:R^2->R^3, f:R^3->R^2
g=lambda v:np.array([v[0]*v[1],np.sin(v[0]),v[1]**2+v[0]])
Dg=lambda v:np.array([[v[1],v[0]],[np.cos(v[0]),0],[1,2*v[1]]])
f=lambda u:np.array([u[0]*u[1]*u[2],np.exp(u[0]-u[2])])
Df=lambda u:np.array([[u[1]*u[2],u[0]*u[2],u[0]*u[1]],[np.exp(u[0]-u[2]),0,-np.exp(u[0]-u[2])]])
a=np.array([.7,-.4]); k=np.array([.6,.8]); L=Df(g(a))@Dg(a); prev=np.inf
for e in (1e-1,1e-2,1e-3,1e-4):
    r=np.linalg.norm(f(g(a+e*k))-f(g(a))-L@(e*k))/e
    assert r<prev/5 and r<10*e; prev=r
print("PASS IB/2010/P3/q12G: D_jG=D_jF-D_nF verified; h(t)=F(0,...,0,t); chain rule remainder o(|k|)")
