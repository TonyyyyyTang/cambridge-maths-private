import numpy as np
def P(p,N):   # truncated; upward step out of the box returned separately
    q=1-p; M=np.zeros((N,N+1))
    for i in range(N):
        M[i,0]=q**(i+1)
        for j in range(1,i+2): M[i,j]=p*q**(i-j+1)
    assert np.allclose(M.sum(1),1); return M
N=1200
for p in (.3,.45,.5,.6,.8):
    q=1-p; M=P(p,N)
    A=np.eye(N-1)-M[1:N,1:N]     # killed at N: lower bound increasing to minimal solution
    h=np.linalg.solve(A,M[1:N,0])
    ex=np.ones(5) if p<=.5 else (q/p)**(np.arange(1,6)+1.)
    print(p,h[:5],ex); assert np.allclose(h[:5],ex,atol=6e-3 if p==.5 else 1e-8)
    ret=q+p*h[0]; print('  return prob to 0:',ret)
for p in (.2,.4):
    q=1-p;n=200; M=P(p,n)[:, :n]; M[-1,-1]+=p
    pi=np.linalg.matrix_power(M,20000)[0]; ex=(1-p/q)*(p/q)**np.arange(n)
    print('stationary',p,abs(pi-ex).max()); assert abs(pi-ex).max()<1e-9
# p=1/2: constant measure is invariant
M=P(.5,400); print('p=1/2 column sums',M.sum(0)[:6]); assert np.allclose(M.sum(0)[:300],1)
print('PASS')
