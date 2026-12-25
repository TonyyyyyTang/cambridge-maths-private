import numpy as np
grid=np.concatenate([[0],np.logspace(-14,0,400001)])
def sup(p,q,n): return (float(n)**p*grid*np.exp(-float(n)**q*grid)).max()
for p,q in ((.5,1),(1,1.5),(1,1),(2,2),(1.5,1),(3,.5)):
    v=[sup(p,q,n) for n in (10,100,1000)]
    for n,w in zip((10,100,1000),v): assert abs(w/(float(n)**(p-q)/np.e)-1)<1e-6
    print('p=%s q=%s sups'%(p,q),['%.4g'%w for w in v],'->0' if p<q else 'not ->0')
    assert (v[2]<.5*v[0])==(p<q)  # expected ratio 100^(p-q)
# pointwise limit 0 even for p>>q (logs)
for p,q,x in ((5,.5,.01),(10,.3,.5)):
    n=1e40; assert p*np.log(n)+np.log(x)-n**q*x<-100
print('pointwise ->0 also for p>q')
for n in (10,10**4,10**8): assert abs(np.exp(-n*(n**-.5)**2)-np.exp(-1))<1e-12
print('exp(-n x^2) at x=n^(-1/2) is 1/e for every n')
x=1-np.concatenate([[0],np.logspace(-12,0,200001)])
f0=lambda x:np.cos(5*x)-np.cos(5); f1=lambda x:np.cos(5*x)
a=[abs(x**n*f0(x)).max() for n in (10,1000,100000)]
b=[abs((x**n*f1(x))[x<1]).max() for n in (10,1000,100000)]
print('f(1)=0: sups',a); print('f(1)!=0: sup over x<1',b,'|f(1)|=%.4f'%abs(np.cos(5)))
assert a[2]<1e-3 and min(b)>=abs(np.cos(5))-1e-6
print('ALL OK')
