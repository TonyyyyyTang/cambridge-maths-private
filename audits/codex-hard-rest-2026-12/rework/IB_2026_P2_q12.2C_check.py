import numpy as np, sympy as sp
from scipy.integrate import quad
def rt(z): return np.sqrt(z-1+0j)*np.sqrt(z+1+0j)      # product of principal roots
f=lambda z,c: rt(z)/(z+c)
z=sp.symbols('z')
for c in (1.05,1.5,3.0):
    assert abs(f(1e7*np.exp(2j),c)-1)<1e-6
    # continuous across x<-1 (off the pole), jump with stated signs on (-1,1)
    for x in (-1.02,-2.2,-7.):
        assert abs(f(x+1e-10j,c)-f(x-1e-10j,c))<1e-5
    for x in (-.9,-.2,.6):
        s=np.sqrt(1-x*x)/(x+c)
        assert abs(f(x+1e-10j,c)-1j*s)<1e-6 and abs(f(x-1e-10j,c)+1j*s)<1e-6
    # C: ellipse round [-1,1] with semi-axis A<c
    A=(1+c)/2; A=min(A,1.4); B=.5
    t=np.linspace(0,2*np.pi,400001)[:-1]; h=t[1]-t[0]
    Z=A*np.cos(t)+1j*B*np.sin(t); dZ=-A*np.sin(t)+1j*B*np.cos(t)
    J=(f(Z,c)*dZ).sum()*h
    assert abs(J+2j*np.pi*(c-np.sqrt(c*c-1)))<1e-8
    W=1/Z; dW=-dZ/Z**2
    g=-np.sqrt(1-W)*np.sqrt(1+W)/W**2/(1+c*W)            # principal: cuts on |zeta|>=1
    assert abs((g*dW).sum()*h-J)<1e-8
    wind=[((dW/(W-p)).sum()*h/(2j*np.pi)).real for p in (0,-1/c,1,-1,2,-5)]
    assert np.allclose(wind,[-1,-1,0,0,0,0],atol=1e-6), wind
    I=quad(lambda x:np.sqrt(1-x*x)/(x+c),-1,1)[0]
    assert abs(I-np.pi*(c-np.sqrt(c*c-1)))<1e-8 and abs(J+2j*I)<1e-7
    print("c=",c,"J=",J,"I=",I,"windings of C' about 0,-1/c,1,-1,2,-5:",np.round(wind,6))
c=sp.Rational(5,4); G=-sp.sqrt(1-z**2)/(z**2*(1+c*z))
assert sp.residue(G,z,0)==c and sp.simplify(sp.limit(G*(z+1/c),z,-1/c)+sp.sqrt(c**2-1))==0
print("residues c and -sqrt(c^2-1) confirmed at c=5/4; ALL OK")
