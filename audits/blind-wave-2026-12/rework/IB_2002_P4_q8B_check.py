import numpy as np
from scipy.integrate import trapezoid
x=np.arange(-14,14,.01); t=np.arange(-14,14,.01)
f=lambda x:np.exp(-x**2/2)*(1+1j*x+.3*x**2)*np.exp(.8j*x)+.5*np.exp(-(x-1.2)**2)
E=np.exp(-1j*np.outer(t,x)); fh=trapezoid(E*f(x),x,axis=1)   # e^{-itx}, no prefactor
worst=0
for k in range(-2,3):
  for l in range(-2,3):
    L=trapezoid(f(x+k)*np.conj(f(x+l)),x); R=trapezoid(abs(fh)**2*np.exp(-1j*(l-k)*t),t)/(2*np.pi)
    worst=max(worst,abs(L-R))
print("identity int f(x+k)conj f(x+l) = (1/2pi) int |fh|^2 e^{-i(l-k)t}: max error",worst); assert worst<1e-8
print("sample (nonzero) value k=1,l=0:",trapezoid(f(x+1)*np.conj(f(x)),x))
# orthogonal example: indicator of [0,1), |fh|^2 = sinc^2(t/2)
t=np.arange(-20000,20000,.02)+.01; P=np.sinc(t/2/np.pi)**2
for m in range(4): print("indicator[0,1): m =",m,"int =",trapezoid(P*np.cos(m*t),t))
# indicator of [0,3/2): overlap at shift 1 is 1/2, so expect 2pi*1/2 = pi
P=(1.5*np.sinc(1.5*t/2/np.pi))**2; v=trapezoid(P*np.cos(t),t); print("indicator[0,1.5): m=1 int =",v,"expected",np.pi); assert abs(v-np.pi)<1e-3
print("ALL PASS")
