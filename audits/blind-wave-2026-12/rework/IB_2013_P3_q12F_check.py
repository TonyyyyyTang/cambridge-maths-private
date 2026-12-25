import numpy as np
rng=np.random.default_rng(1)
for n in range(1,9):
    for _ in range(200):
        x=rng.normal(size=n); a=abs(x).sum(); m=abs(x).max()
        assert m<=a+1e-12 and a<=n*m+1e-12
    o=np.ones(n); e=np.eye(n)[0]
    assert abs(o).sum()==n*abs(o).max() and abs(e).sum()==abs(e).max()   # constants sharp
# 2,3: ratio ||x||_1/||x||_inf, and phi(x)=sum x_i on the sup-norm unit ball, unbounded
for N in (10,1000,10**5):
    x=np.ones(N); assert abs(x).max()==1 and x.sum()==N
# 5: f_n=max(e^-|x|-1/n,0)
t=np.linspace(-60,60,240001); f=np.exp(-abs(t))
for n in (2,5,50,1000):
    fn=np.maximum(f-1/n,0)
    assert abs(fn-f).max()<=1/n+1e-15
    assert np.all(fn[abs(t)>np.log(n)+1e-9]==0)
    for k in (n+1,3*n): assert abs(fn-np.maximum(f-1/k,0)).max()<=1/n-1/k+1e-12
print("PASS: sharp constants 1 and n; unbounded ratio; truncated exponentials Cauchy, support |x|<=log n, limit e^-|x|")
