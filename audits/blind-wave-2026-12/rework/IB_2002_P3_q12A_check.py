import numpy as np, mpmath as mp
from scipy.linalg import eigh
def Glit(x,xi,mu):
    k=mp.sqrt(-mu) if mu else 0; a,b=min(x,xi),max(x,xi)
    return -a*(mp.pi-b)/mp.pi if mu==0 else mp.re(-mp.sin(k*a)*mp.sin(k*(mp.pi-b))/(k*mp.sin(k*mp.pi)))
n=np.arange(1,400001.)
for x,xi,mu in [(0.7,1.9,0),(2.2,0.5,-0.37),(1.1,1.1,1.6),(np.pi/2,np.pi/2,-2.5)]:
    s=2/np.pi*np.sum(np.sin(n*x)*np.sin(n*xi)/(-n**2-mu)); print('L=y":',x,xi,mu,float(Glit(x,xi,mu)),s)
# jump +1 and ODE residual
xi,mu,h=1.2,-0.37,1e-6
print('jump',float((Glit(xi+2*h,xi,mu)-Glit(xi+h,xi,mu)-Glit(xi-h,xi,mu)+Glit(xi-2*h,xi,mu))/h))
print('ODE',float(mp.diff(lambda s:Glit(s,xi,mu),0.5,2)-mu*Glit(0.5,xi,mu)))
print('sum odd', float(mp.nsum(lambda m:1/(2*m+1)**2,[0,mp.inf])), np.pi**2/8)
# general theorem: p=1+x, q=2+cos x, r=1+x^2 on [0,1], finite differences
N=800;h=1/N;X=np.linspace(0,1,N+1)[1:-1]
P=lambda x:1+x
A=np.diag((P(X-h/2)+P(X+h/2))/h**2+2+np.cos(X))-np.diag(P(X[:-1]+h/2)/h**2,1)-np.diag(P(X[:-1]+h/2)/h**2,-1)
r=1+X**2; lam,Y=eigh(A,np.diag(r)); Y/=np.sqrt(h)
mu=20.0; j=300; e=np.zeros(N-1); e[j]=1/h
G=np.linalg.solve(A-mu*np.diag(r),e)
S=(Y[:,:120]*Y[j,:120]/(lam[:120]-mu)).sum(1)
print('general: lam1..3',lam[:3],'max|G|',abs(G).max(),'120-term error',abs(G-S).max())
