import numpy as np
x=np.concatenate([[0],np.logspace(-9,9,200001)])
def err(eps,n,x=x):
    e=eps(x/n); return e/(np.sqrt(x*x+e)+x+(e==0)*(x==0))
# eps=t^2 : sup over |x|<=L is L(sqrt(1+1/n^2)-1), unbounded in L
for n in (1,10,100):
    v=[err(lambda t:t*t,n,np.array([L]))[0] for L in (1e3,1e6,1e9)]
    assert np.allclose(v,[L*(np.sqrt(1+1/n**2)-1) for L in (1e3,1e6,1e9)],rtol=1e-4); assert v[2]>1e4
    print('eps=t^2, n=%d, error at x=1e3,1e6,1e9:'%n,v)
# linear bound: sup|f_n-|x||<=M/n
for name,eps,M in (('|t|',lambda t:abs(t),1),('3|sin t|',lambda t:3*abs(np.sin(t)),3),('min(5t^2,5|t|)',lambda t:np.minimum(5*t*t,5*abs(t)),5)):
    for n in (1,10,100,1000):
        s=err(eps,n).max(); assert s<=M/n*(1+1e-12)
    print('eps=%s: sup error at n=1000 is %.3g <= M/n = %.3g'%(name,s,M/1000))
