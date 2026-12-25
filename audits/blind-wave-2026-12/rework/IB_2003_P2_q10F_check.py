import numpy as np, sympy as sp
rng=np.random.default_rng(1); N=lambda A:np.linalg.norm(A,2)
def adj(A):
    n=len(A); C=np.array([[(-1)**(i+j)*np.linalg.det(np.delete(np.delete(A,i,0),j,1)) if n>1 else 1. for j in range(n)] for i in range(n)]); return C.T
ok=True
for _ in range(2000):
    n=rng.integers(1,6); A,B=rng.normal(size=(2,n,n)); s=rng.normal(size=(n,50)); s/=np.linalg.norm(s,axis=0)
    ok&=np.linalg.norm(A@s,axis=0).max()<=N(A)+1e-12 and N(A@B)<=N(A)*N(B)+1e-10 and N(A+B)<=N(A)+N(B)+1e-10 and abs(A).max()<=N(A)+1e-12
print('norm, submultiplicative, entry bounds:',bool(ok))
for n in range(1,6):
    for rk in range(max(n-2,0),n+1):
        A=rng.normal(size=(n,rk))@rng.normal(size=(rk,n)); H=rng.normal(size=(n,n)); h=1e-4
        fd=(np.linalg.det(A+h*H)-np.linalg.det(A-h*H))/(2*h)
        print('n',n,'rank',rk,'fd',round(fd,6),'tr(adj A H)',round(np.trace(adj(A)@H),6),'error',f'{abs(fd-np.trace(adj(A)@H)):.1e}')
t=sp.symbols('t')
for n in (2,3,4):
    A=sp.Matrix(n,n,sp.symbols(f'a:{n*n}')); H=sp.Matrix(n,n,sp.symbols(f'h:{n*n}'))
    lin=sp.expand((sp.eye(n)+t*H).det(method='berkowitz')).coeff(t,1); print('symbolic n',n,"d'(I)=tr:",sp.expand(lin-H.trace())==0,end=' ')
    if n<4:
        gen=sp.expand((A+t*H).det(method='berkowitz')).coeff(t,1); print("d'(A)=tr(adj A H):",sp.expand(gen-(A.adjugate()*H).trace())==0,'| with the untransposed cofactor matrix:',sp.expand(gen-(A.adjugate().T*H).trace())==0,end='')
    print()
