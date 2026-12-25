# Tabulated means/variances/mgfs against direct summation or quadrature of the stated pmf/pdf.
import numpy as np
from math import comb, factorial
from scipy.integrate import quad
from scipy.special import gamma as G, gammaln
from scipy import stats
def D(name,pmf,ks,m,v,M=None,t=.1):
    p=np.array([pmf(k) for k in ks]); k=np.array(list(ks),float)
    ok=np.isclose(p.sum(),1) and np.isclose((p*k).sum(),m) and np.isclose((p*(k-m)**2).sum(),v) and (M is None or np.isclose((p*np.exp(t*k)).sum(),M(t)))
    print(name,"ok" if ok else "FAIL"); assert ok
def Q(name,f,lo,hi,m,v,M=None,t=.1):
    I=lambda g:quad(g,lo,(lo+1 if np.isfinite(lo) else 0),limit=400)[0]+quad(g,(lo+1 if np.isfinite(lo) else 0),hi,limit=400)[0] if not np.isfinite(hi) else quad(g,lo,hi,limit=400)[0]
    ok=np.isclose(I(f),1,rtol=1e-6) and np.isclose(I(lambda x:x*f(x)),m,atol=1e-6) and np.isclose(I(lambda x:(x-m)**2*f(x)),v,rtol=1e-5)
    if M: ok=ok and np.isclose(I(lambda x:np.exp(t*x)*f(x)),M(t),rtol=1e-6)
    print(name,"ok" if ok else "FAIL"); assert ok
n,p,q,L=9,.3,.7,2.4; e=np.exp
D("Bin",lambda k:comb(n,k)*p**k*q**(n-k),range(n+1),n*p,n*p*q,lambda t:(q+p*e(t))**n)
D("Geom",lambda k:p*q**(k-1),range(1,400),1/p,q/p**2,lambda t:p*e(t)/(1-q*e(t)))
D("NegBin r=3",lambda k:comb(k-1,2)*p**3*q**(k-3),range(3,400),3/p,3*q/p**2,lambda t:(p*e(t)/(1-q*e(t)))**3)
D("Poisson",lambda k:e(-L)*L**k/factorial(k),range(80),L,L,lambda t:e(L*(e(t)-1)))
N,pr=5,(.2,.3,.5); S=[(i,j,N-i-j) for i in range(N+1) for j in range(N+1-i)]
w=[factorial(N)/(factorial(i)*factorial(j)*factorial(k))*pr[0]**i*pr[1]**j*pr[2]**k for i,j,k in S]
c=sum(W*s[0]*s[1] for W,s in zip(w,S))-N*pr[0]*N*pr[1]; assert np.isclose(sum(w),1) and np.isclose(c,-N*pr[0]*pr[1]); print("Multinomial cov ok")
a,b=2.5,3.5
Q("Uniform(1,4)",lambda x:1/3,1,4,2.5,9/12,lambda t:(e(4*t)-e(t))/(3*t))
Q("Exp",lambda x:L*e(-L*x),0,np.inf,1/L,1/L**2,lambda t:L/(L-t))
Q("Gamma",lambda x:L**a*x**(a-1)*e(-L*x)/G(a),0,np.inf,a/L,a/L**2,lambda t:(L/(L-t))**a)
Q("Beta",lambda x:G(a+b)/G(a)/G(b)*x**(a-1)*(1-x)**(b-1),0,1,a/(a+b),a*b/((a+b)**2*(a+b+1)))
Q("Normal",lambda x:e(-(x-.5)**2/(2*1.7))/np.sqrt(2*np.pi*1.7),-np.inf,np.inf,.5,1.7,lambda t:e(.5*t+1.7*t*t/2))
Q("chi2_5",lambda x:x**1.5*e(-x/2)/(2**2.5*G(2.5)),0,150,5,10  # finite cut-off: the tail beyond 150 is negligible and e^{tx} would overflow
 ,lambda t:(1-2*t)**-2.5)
Q("t_7",lambda x:G(4)/(np.sqrt(7*np.pi)*G(3.5))*(1+x*x/7)**-4,-np.inf,np.inf,0,7/5)
m_,n_=4,11
Q("F_4,11",lambda x:G(7.5)/G(2)/G(5.5)*(m_/n_)**2*x**1*(1+m_*x/n_)**-7.5,0,np.inf,n_/(n_-2),2*n_**2*(m_+n_-2)/(m_*(n_-2)**2*(n_-4)))
# relations, by simulation
rng=np.random.default_rng(1); K=200000
ks=lambda s,d:stats.kstest(s,d.cdf).pvalue
Z=rng.standard_normal((12,K))
r={"-log(1-U)/L ~ Exp":ks(-np.log(1-rng.random(K))/L,stats.expon(scale=1/L)),
"sum Z^2 ~ chi2_4":ks((Z[:4]**2).sum(0),stats.chi2(4)),
"t_5":ks(Z[0]/np.sqrt((Z[1:6]**2).mean(0)),stats.t(5)),
"F_3,6":ks((Z[:3]**2).mean(0)/(Z[3:9]**2).mean(0),stats.f(3,6)),
"Gamma ratio ~ Beta":ks((lambda x,y:x/(x+y))(rng.gamma(a,size=K),rng.gamma(b,size=K)),stats.beta(a,b))}
print({k:round(v,3) for k,v in r.items()}); assert min(r.values())>1e-3
print("ALL OK")
