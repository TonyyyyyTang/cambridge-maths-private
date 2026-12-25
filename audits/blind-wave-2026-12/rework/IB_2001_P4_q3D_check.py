import numpy as np, sympy as sp
from scipy import stats
# least squares minimiser, symbolic n=4
b=sp.symbols('b'); x=sp.symbols('x1:5',real=True); y=sp.symbols('y1:5',real=True)
S=sum((yi-b*xi)**2 for xi,yi in zip(x,y)); bh=sum(p*q for p,q in zip(x,y))/sum(p*p for p in x)
assert sp.simplify(sp.solve(sp.diff(S,b),b)[0]-bh)==0
assert sp.simplify(S.subs(b,bh)-(sum(q*q for q in y)-sum(p*q for p,q in zip(x,y))**2/sum(p*p for p in x)))==0
print("minimiser and RSS formula: ok")
# simulation: law of bhat, RSS, T, and F=T^2 form
rng=np.random.default_rng(1); X=np.array([-1.,.5,2.,3.,0.,1.2]); n=len(X); beta,sig=1.7,2.3; N=200000
Y=beta*X+sig*rng.standard_normal((N,n)); Sxx=X@X
bhat=Y@X/Sxx; R=((Y-bhat[:,None]*X)**2).sum(1); s=np.sqrt(R/(n-1)); T=(bhat-beta)*np.sqrt(Sxx)/s
print("KS p-values: bhat",stats.kstest((bhat-beta)*np.sqrt(Sxx)/sig,'norm').pvalue,
 "RSS",stats.kstest(R/sig**2,'chi2',args=(n-1,)).pvalue,"T vs t_{n-1}",stats.kstest(T,'t',args=(n-1,)).pvalue)
ps=[]
for seed in range(2,12):
    r=np.random.default_rng(seed); Z=beta*X+sig*r.standard_normal((N,n)); h=Z@X/Sxx
    ps.append(stats.kstest(((Z-h[:,None]*X)**2).sum(1)/sig**2,'chi2',args=(n-1,)).pvalue)
print("RSS KS p-values, ten further seeds:",np.round(ps,3)); assert min(ps)>1e-3
print("T vs t_{n-2} (should be rejected)",stats.kstest(T,'t',args=(n-2,)).pvalue)
size=np.mean(abs(T)>stats.t.ppf(.975,n-1)); print("size of nominal 5% test:",size); assert abs(size-.05)<.002
# likelihood ratio is a monotone function of T^2
R0=((Y-beta*X)**2).sum(1); assert np.allclose(R0/R,1+T**2/(n-1)); print("R0/R1 = 1+T^2/(n-1): ok")
print("ALL PASS")
