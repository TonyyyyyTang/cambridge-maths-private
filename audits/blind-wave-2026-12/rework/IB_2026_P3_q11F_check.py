import numpy as np
rng=np.random.default_rng(3)
A=np.array([[.6,5,-3],[0,.7,8],[0,0,-.5]]); n=3
rad=max(abs(np.linalg.eigvals(A)))
# rho from three different induced norms
def lim(o,k=2**14):
    s=0.;B=np.eye(n);P=A.copy();lg=0.
    # scaled repeated squaring
    e=1
    while e<k:
        P=P@P;lg*=2;m=abs(P).max();P=P/m;lg+=np.log(m);e*=2
    return np.exp((lg+np.log(np.linalg.norm(P,o)))/k)
r=[lim(o) for o in (1,2,np.inf)]; print("||A^k||^(1/k), three norms:",r,"spectral radius",rad)
assert np.allclose(r,rad,atol=2e-3)
print("||A||_2 = %.3f, so A is not a Euclidean contraction"%np.linalg.norm(A,2)); assert np.linalg.norm(A,2)>1
al=.85; pw=[np.eye(n)]
for _ in range(400): pw.append(pw[-1]@A)
W=np.array([al**-m*P for m,P in enumerate(pw)])
na=lambda v:np.linalg.norm(W@v,axis=1).max()
w=0
for _ in range(5000):
    u,v=rng.normal(size=(2,n)); w=max(w,na(A@v)/na(v)); assert na(u+v)<=na(u)+na(v)+1e-9 and na(v)>=np.linalg.norm(v)-1e-12
print("max ||Av||_a/||v||_a = %.6f, alpha ="%w,al); assert w<=al+1e-9
assert np.allclose(sum(pw),np.linalg.inv(np.eye(n)-A))
b=rng.normal(size=n);x=rng.normal(size=n)*50
for _ in range(400): x=A@x+b
assert np.allclose(x,np.linalg.solve(np.eye(n)-A,b))
print("OK")
