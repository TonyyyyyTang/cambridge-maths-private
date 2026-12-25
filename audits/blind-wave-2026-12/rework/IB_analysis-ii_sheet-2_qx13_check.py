# Runs the finite-net construction of (c) on f_{a,c}(x)=c sin(a x), a in[0,3], c in[-1,1], X=[0,1]
# (|f'|<=3, |f|<=1) and measures the sup distances; also the non-equicontinuous family sin(n pi x).
import numpy as np, itertools
rng=np.random.default_rng(1); X=np.linspace(0,1,2001)
for eps in(0.8,0.4,0.2):
    r=eps/12*0.999                      # U_x=(x-r,x+r) gives |f(x)-f(y)|<eps/4
    xs=np.arange(0.9*r,1+r,1.9*r).clip(0,1)
    assert np.all(np.min(abs(X[:,None]-xs[None]),axis=1)<r)
    net={}; worst=0
    for k in range(6000):
        a,c=rng.uniform(0,3),rng.uniform(-1,1); fx=c*np.sin(a*X)
        key=tuple(np.floor((c*np.sin(a*xs)+1)/(eps/4*0.999)).astype(int))
        if key in net: worst=max(worst,np.max(abs(fx-net[key])))
        else: net[key]=fx
    print('eps',eps,'boxes used',len(net),'worst sup distance to representative',round(worst,4)); assert worst<eps
# bounded but not equicontinuous: pairwise sup distances stay large
S=[np.sin(n*np.pi*X) for n in range(1,41)]
m=min(np.max(abs(p-q)) for p,q in itertools.combinations(S,2)); print('min sup distance among sin(n pi x), n<=40:',round(m,3)); assert m>=1
