import numpy as np, sympy as sp
E=np.eye(60); D=abs(E[:,None]-E[None]).max(2); assert (D[~np.eye(60,dtype=bool)]==1).all(); print("||e^n-e^m||_inf=1 for n!=m")
h=1/np.arange(1,100001); 
for n in (10,100,1000):
    t=h.copy(); t[n:]=0; assert abs(abs(t-h).max()-1/(n+1))<1e-15
i=sp.symbols('i',positive=True,integer=True); print("truncation distance 1/(n+1); harmonic sum converges?",sp.Sum(1/i,(i,1,sp.oo)).is_convergent())
# last part: construct y from an unbounded x hidden among zeros and small terms
N=200000; x=np.where(np.arange(1,N+1)%7==0,(-1.)**np.arange(1,N+1)*np.log(np.arange(1,N+1)+1)*2,1/np.arange(1,N+1))
y=np.zeros(N); last=-1; K=0
for k in range(1,5):
    c=[j for j in np.nonzero(abs(x)>=2**k)[0] if j>last]
    if not c: break
    last=c[0]; y[last]=np.sign(x[last])/2**k; K=k
print("blocks",K,"sum|y| =",abs(y).sum(),"terms at chosen indices",(x*y)[y!=0]); assert abs(y).sum()<=1 and ((x*y)[y!=0]>=1).all()
