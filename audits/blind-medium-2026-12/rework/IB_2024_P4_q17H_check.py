import numpy as np
from scipy import stats, optimize
rng=np.random.default_rng(3)
x=np.array([.5,1.,2.5,4.,4.5,7.]); n=len(x); xb=x.mean(); S=((x-xb)**2).sum()
al,be,sg=1.2,-.7,1.5; y=al+be*x+sg*rng.normal(size=n)
b=((x-xb)*(y-y.mean())).sum()/S; a=y.mean()-b*xb
f=lambda p:((y-p[0]-p[1]*x)**2).sum(); g=lambda p:((y-p[0]-p[1]*(x-xb))**2).sum()
r1=optimize.minimize(f,[0,0],tol=1e-12).x; r2=optimize.minimize(g,[0,0],tol=1e-12).x
assert np.allclose(r1,[a,b],atol=1e-5) and np.allclose(r2,[y.mean(),b],atol=1e-5) and abs(a-y.mean())>.1
R=400000; Y=al+be*x+sg*rng.normal(size=(R,n)); m=Y.mean(1); B=((Y-m[:,None])@(x-xb))/S
rss=((Y-m[:,None]-B[:,None]*(x-xb))**2).sum(1); ap=al+be*xb
c1=(abs(m-ap)<=stats.norm.ppf(.975)*sg/np.sqrt(n)).mean()
c2=(abs(m-ap)<=stats.t.ppf(.975,n-2)*np.sqrt(rss/(n-2)/n)).mean()
print("var ratio",m.var()/(sg**2/n),"coverage known",c1,"unknown",c2,"RSS/sigma^2 mean, var",rss.mean()/sg**2,rss.var()/sg**4,"corr",np.corrcoef(m,rss)[0,1])
assert abs(c1-.95)<.002 and abs(c2-.95)<.002 and abs(rss.mean()/sg**2-(n-2))<.03
print("PASS")
