import numpy as np
x=np.concatenate([np.linspace(0,50,5001),np.logspace(2,9,2000)])
for n in (1,10,100,1000,10**4):
    f=np.minimum(x,n)
    d4=np.abs(np.arctan(f)-np.arctan(x)).max(); d3=np.abs(f-x).max()
    assert d4<=np.pi/2-np.arctan(n)+1e-12 and d3>1e8
    print(n,"sup d4 = %.5f"%d4,"sup d3 (over sample up to 1e9) = %.3g"%d3)
# d2=min(1,|x-y|): triangle inequality, and d2/d1 -> 0
r=np.random.default_rng(0).normal(scale=2,size=(100000,3)); d=lambda a,b: np.minimum(1,np.abs(a-b))
assert (d(r[:,0],r[:,2])<=d(r[:,0],r[:,1])+d(r[:,1],r[:,2])+1e-12).all()
print("d2(0,n)/d1(0,n) at n=1e6:",d(0,1e6)/1e6)
# x^n: sup over [0,1) of |x^n-0| >= 1/2 at x=2^(-1/n)
assert all(abs((2**(-1/n))**n-.5)<1e-9 for n in range(1,1000)); print("x^n not uniformly convergent: ok")
