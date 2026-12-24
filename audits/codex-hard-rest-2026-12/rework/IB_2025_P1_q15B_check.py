"""Independent route: superpose the Coulomb potentials Q_i/(4 pi eps0 max(r,r_i))."""
import sympy as sp
r,R,q,e=sp.symbols('r R q epsilon0',positive=True)
Q=[q,-2*q,q]; K=1/(4*sp.pi*e); rad=[1,2,3]
def sup(mid):  # potential in the region containing r = mid*R
    return sum(Qi*K/(r if mid>a else a*R) for Qi,a in zip(Q,rad))
claim={sp.Rational(1,2):(q*K/(3*R),0),
       sp.Rational(3,2):(q*K*(1/r-sp.Rational(2,3)/R), q*K/r**2),
       sp.Rational(5,2):(-q*K*(1/r-sp.Rational(1,3)/R),-q*K/r**2),
       sp.Integer(4):(sp.Integer(0),sp.Integer(0))}
for m,(ph,E) in claim.items():
    assert sp.simplify(sup(m)-ph)==0, m
    assert sp.simplify(-sp.diff(sup(m),r)-E)==0, m
# discrete pairwise + self energy of shells
U1=sp.simplify(sum(Q[i]*Q[j]*K/(max(rad[i],rad[j])*R) for i in range(3) for j in range(3))/2)
lims=[(0,R),(R,2*R),(2*R,3*R),(3*R,sp.oo)]
U2=sp.simplify(sum(e/2*sp.integrate(sp.diff(sup(m),r)**2*4*sp.pi*r**2,(r,a,b)) for m,(a,b) in zip(claim,lims)))
target=q**2/(12*sp.pi*e*R)
assert sp.simplify(U1-target)==0 and sp.simplify(U2-target)==0
print("phi, E in four regions OK; U(charges) =",U1,"; U(field) =",U2)
