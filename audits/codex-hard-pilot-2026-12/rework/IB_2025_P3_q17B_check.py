"""Orthogonal polynomials / Jacobi matrices: both index readings of part (c)."""
import numpy as np, sympy as sp
# (b) symbolically for n=2..6
x=sp.symbols('x'); al=sp.symbols('a1:7'); be=sp.symbols('b1:7',positive=True)
P=[sp.Integer(1),x-al[0]]
for n in range(2,7): P.append(sp.expand((x-al[n-1])*P[-1]-be[n-1]*P[-2]))
for n in range(2,7):
    A=sp.zeros(n)
    for i in range(n): A[i,i]=al[i]
    for i in range(1,n): A[i,i-1]=A[i-1,i]=sp.sqrt(be[i])
    assert sp.expand((x*sp.eye(n)-A).det(method='berkowitz')-P[n])==0
print("(b) det(xI-A_n)=P_n symbolically, n=2..6: ok")
# (a),(c) numerically: monic Gram-Schmidt (not the recurrence) on a fine Gauss grid
X,W=np.polynomial.legendre.leggauss(400)
wts={'1':1+0*X,'(1+x)^3':(1+X)**3,'sqrt(1-x)e^(2x)':np.sqrt(1-X)*np.exp(2*X),'1/sqrt(1-x^2)':1/np.sqrt(1-X**2)}
N=9
for name,w in wts.items():
    ip=lambda f,g:np.sum(W*w*f*g)
    p=[];c=[]
    for n in range(N+1):
        v=X**n; co=np.zeros(N+1); co[n]=1
        for _ in range(3):
            for q,d in zip(p,c):
                r=ip(v,q)/ip(q,q); v=v-r*q; co=co-r*d
        p.append(v);c.append(co)
    alpha=np.array([ip(q,X*q)/ip(q,q) for q in p])
    beta=np.array([np.nan]+[ip(p[k],p[k])/ip(p[k-1],p[k-1]) for k in range(1,N+1)])
    J=lambda s,n:np.diag(alpha[s:s+n])+np.diag(np.sqrt(beta[s+1:s+n]),1)+np.diag(np.sqrt(beta[s+1:s+n]),-1)
    for n in range(1,N):
        z=np.roots(c[n][:n+1][::-1]); assert abs(z.imag).max()<1e-9
        z=np.sort(z.real); assert -1<z[0] and z[-1]<1 and (n==1 or np.diff(z).min()>1e-3)
        assert np.allclose(np.linalg.eigvalsh(J(0,n)),z,atol=1e-6)      # shifted reading: zeros of p_n
        e=np.linalg.eigvalsh(J(1,n))                                    # literal reading
        assert -1<e[0] and e[-1]<1 and (n==1 or np.diff(e).min()>1e-3)
    print(f"w={name}: zeros simple in (-1,1); shifted eig = zeros; literal eig distinct in (-1,1); literal n=2 eig",np.linalg.eigvalsh(J(1,2)).round(6),"zeros p_2",np.sort(np.roots(c[2][:3][::-1]).real).round(6))
