import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded
# hbar=m=1, anharmonic potential on a grid; states = lowest 40 eigenvectors
N=1200; x=np.linspace(-12,12,N); h=x[1]-x[0]; V=.5*x**2+.1*x**4+.3*x
d=1/h**2+V; o=-.5/h**2*np.ones(N-1)
E,S=eigh_tridiagonal(d,o,select='i',select_range=(0,39)); S/=np.sqrt(h)
assert np.abs(h*S.T@S-np.eye(40)).max()<1e-10
n=np.arange(40); w=.5**(n+1); Psi=(S*np.sqrt(w)).sum(1).astype(complex)
Happ=lambda f:d*f+np.r_[o*f[1:],0]+np.r_[0,o*f[:-1]]
stats=lambda f:(h*np.vdot(f,f).real,h*np.vdot(f,Happ(f)).real,abs(h*S.T@f)**2)
# independent time evolution: Crank-Nicolson, no use of the eigen-expansion
T,K=.5,5000; dt=T/K; ab=np.zeros((3,N),complex); ab[0,1:]=.5j*dt*o; ab[1]=1+.5j*dt*d; ab[2,:-1]=.5j*dt*o
f=Psi.copy()
for k in range(K): f=solve_banded((1,1),ab,f-.5j*dt*Happ(f))
pred=(S*np.sqrt(w)*np.exp(-1j*E*T)).sum(1)
wf=np.sqrt(h*np.sum(abs(f-pred)**2)); assert wf<1e-2
for g in (Psi,f):
    a,e,p=stats(g); assert abs(a-1)<1e-8 and abs(e-(w*E).sum())<1e-7 and np.abs(p-w).max()<1e-8
print("PASS: wavefunction L2 error",wf,"; norm, <H>=",(w*E).sum(),", |c_m|^2=2^-(m+1) at t=0 and t=0.5")
print("overlap of Psi(T) with Psi(0):",abs(h*np.vdot(Psi,f)),"(state really changes)")
m=np.arange(200); print("oscillator sum (n+1/2)/2^(n+1) =",((m+.5)*.5**(m+1)).sum())
