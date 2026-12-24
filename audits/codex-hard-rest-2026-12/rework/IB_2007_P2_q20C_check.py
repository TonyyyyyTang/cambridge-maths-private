import numpy as np, sympy as sp
# invariant measure rho^i for all p (symbolic, several columns j)
p=sp.symbols('p',positive=True); q=1-p; rho=p/q
P=lambda i,j: q*p**j if i==0 else (q*p**(j-i+1) if j>=i-1 else 0)
for j in range(7):
    assert sp.simplify(sum(rho**i*P(i,j) for i in range(j+2))-rho**j)==0
# hitting probabilities: monotone iteration h <- P h from h=0 gives the minimal solution
def hit(pv,N=1500,it=6000):
    qv=1-pv; h=np.zeros(N);h[0]=1
    for _ in range(it):
        # Ph(i)=q sum_k p^k h(i-1+k): backward recursion S_m = q h_m + p S_{m+1}
        # use linear solve-free vectorised convolution
        ker=qv*pv**np.arange(200)
        ext=np.concatenate([h,np.zeros(200)])
        S=np.convolve(ext,ker[::-1])[199:199+N]
        new=h.copy(); new[1:]=S[:-1]
        if abs(new-h).max()<1e-13: break
        h=new
    return h
for pv in (0.3,0.45,0.6,0.75):
    h=hit(pv,N=600); a=min(1,(1-pv)/pv)
    print("p",pv,"h1,h2,h3",np.round(h[1:4],6),"predicted",[round(a**i,6) for i in (1,2,3)])
    assert np.allclose(h[1:4],[a,a*a,a**3],atol=1e-4)
# p=1/2: P_1(hit 0 by n) -> 1 slowly (null): 1-h ~ n^{-1/2}
for it in (1000,4000):
    print("p 0.5 P_1(not hit 0 by",it,") =",round(1-hit(0.5,1500,it)[1],5))
# positive recurrent: simulated occupation against (1-rho)rho^i
rng=np.random.default_rng(0); pv=0.3; r=pv/(1-pv); x=0; T=400000; A=rng.geometric(1-pv,T)-1; c=np.zeros(200)
for s in A: x=max(x-1,0)+s; c[x]+=1
print("p 0.3 occupation",np.round(c[:5]/T,4),"pi",[round((1-r)*r**i,4) for i in range(5)])
assert np.allclose(c[:5]/T,[(1-r)*r**i for i in range(5)],atol=0.006)
print("PASS")
