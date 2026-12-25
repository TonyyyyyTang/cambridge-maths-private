import numpy as np
from scipy.integrate import solve_ivp
# (a) two solutions of y'=2 sqrt|y|, y(0)=0
x=np.linspace(-1,1,2001); y=np.where(x>0,x*x,0); dy=np.where(x>0,2*x,0)
assert np.allclose(dy,2*np.sqrt(np.abs(y)))
# (b) Lipschitz approximants f_k=min_{s,t} f(s,t)+k(|x-s|+|y-t|): const k, -M<=f_k<=f, uniform convergence
g=np.linspace(-1,1,81); X,Y=np.meshgrid(g,g,indexing='ij'); h=g[1]-g[0]
f=2*np.sqrt(np.abs(Y))*np.cos(3*X)+np.sqrt(np.abs(X)); M=np.abs(f).max(); D=np.abs(g[:,None]-g[None,:])
errs=[]
for k in (2,4,8,16,32):
    F=np.min(f[None,:,:]+k*D[:,:,None],axis=1)          # inf over s
    F=np.min(F[:,None,:]+k*D[None,:,:],axis=2)          # inf over t
    lip=max(np.abs(np.diff(F,axis=0)).max(),np.abs(np.diff(F,axis=1)).max())/h
    assert lip<=k+1e-9 and np.all(F<=f+1e-12) and np.all(F>=-M-1e-12); errs.append((f-F).max())
print("sup|f-f_k|",np.round(errs,4)); assert all(np.diff(errs)<=1e-12) and errs[-1]<.3*errs[0]
# (b)/(c) f=2sqrt|y|: two uniformly convergent Lipschitz families with different limits
t=np.linspace(-2,2,400001)
for k in (10,100,1000):
    A=np.minimum(2*np.sqrt(abs(t)),k*abs(t)); B=2*np.sqrt(abs(t)+1/k**2); T=2*np.sqrt(abs(t))
    s=solve_ivp(lambda x,y:2*np.sqrt(abs(y)+1/k**2),(0,1),[0.],rtol=1e-9,atol=1e-12).y[0,-1]
    print(k,"sup errors",abs(A-T).max(),abs(B-T).max(),"limits at x=1: A ->0, B ->",s,"exact",1+2/k)
    assert abs(s-(1+2/k))<1e-5 and abs(A-T).max()<=1/k+1e-6 and abs(B-T).max()<=2/k+1e-9
print("PASS")
