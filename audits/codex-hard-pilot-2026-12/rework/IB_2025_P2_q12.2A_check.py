import sympy as sp, numpy as np
z,w=sp.symbols('z w')
# (a) polarisation, and the test polynomial isolates the leading Laurent coefficient
q=sp.Function('q')(z)
assert sp.expand(((q+1)/2)**2-((q-1)/2)**2-q)==0
a=sp.Rational(1,2)+sp.I
for m in (1,2,3,5):
    c=sp.Integer(3)-2*sp.I
    f=c/(z-a)**m+(5/(z-a)**(m-1) if m>1 else 0)+sp.exp(z)/(z+2)
    p1,p2=((z-a)**(m-1)+1)/2,((z-a)**(m-1)-1)/2
    th=np.linspace(0,2*np.pi,400,endpoint=False); Z=complex(a)+.5*np.exp(1j*th)
    F=sp.lambdify(z,f,'numpy'); P=sp.lambdify(z,p1,'numpy'); Q=sp.lambdify(z,p2,'numpy')
    I=np.mean((P(Z)**2-Q(Z)**2)*F(Z)*1j*(Z-complex(a)))*2*np.pi
    assert abs(I-2j*np.pi*complex(c))<1e-9
# (b)(ii) for each k>=2 one of theta=pi/2k,3pi/2k lies in (0,pi) with a*sin(k theta)<0
for k in range(2,60):
    for s in (1,-1):
        assert any(0<t<np.pi and s*np.sin(k*t)<-.99 for t in (np.pi/2/k,3*np.pi/2/k))
# example h=2z satisfies everything; h=z+z^3 (h'(0)=1) shows hypothesis v>0 fails nearby for higher terms
assert (lambda Z:(Z+Z**3).imag)(2*np.exp(1j*np.pi/2))<0
print("PASS")
