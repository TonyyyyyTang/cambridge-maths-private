Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/fluid-dynamics/sheet-2/qx10 (original question 10, page 2)

transcription: ok (compared word for word with the 150 dpi render of page 2; no conventions are printed at the head of the sheet).

## Solution

**Potential.** Uniform stream: Ux. Source: radial velocity q/(2 pi r) (flux q through every circle), potential (q/2pi) ln r. So
  phi = Ux + (q/2pi) ln sqrt(x^2+y^2) = U(x + a ln r), a = q/(2 pi U).

**Stagnation point.** u = U + Ua x/r^2, v = Ua y/r^2. v=0 iff y=0; then u = U(1+a/x) = 0 iff x=-a. So (-a,0) is a stagnation point, and the only one.

**Streamfunction.** With psi = Ur sin(theta) + Ua theta:
  (1/r) psi_theta = U cos(theta) + Ua/r = phi_r, and -psi_r = -U sin(theta) = (1/r) phi_theta.
So psi is the streamfunction (up to a constant). It is many-valued because of the net flux q: going once round the source adds 2 pi U a = q. Take 0<=theta<2 pi, with the cut on the positive x axis.

**Dividing streamline.** At the stagnation point r=a, theta=pi, psi = pi U a. The streamline psi = pi U a is y + a theta = pi a, i.e. r sin(theta) = a(pi - theta). Either theta=pi (the negative x axis, any r: includes the incoming streamline x<-a and the segment -a<x<0) or
  r = a(pi-theta)/sin(theta), y = a(pi-theta), 0<theta<2 pi (with r=a at theta=pi).
Put s=pi-theta in (-pi,pi): (x,y) = a(-s cot s, s), symmetric in y. For 0<s<pi, d(-s cot s)/ds = (s - sin s cos s)/sin^2 s > 0 since 2s > sin 2s, so x increases from -a (s->0) to +infinity (s->pi). So the curve C is a single smooth curve through (-a,0), crossing the axis at right angles there, open downstream, enclosing the origin.

**Sketch must show:** source at O; stagnation point at (-a,0) with the incoming axis streamline ending there and dividing; the curve C with blunt nose, asymptotic to y=+-pi a; source streamlines inside C leaving O in all directions, those going upstream turning back, all tending to horizontal lines |y|<pi a; outside, stream coming from the left, deflected round C, each displaced outwards, becoming horizontal downstream; symmetry in the x axis; arrows.

**Semi-infinite body.** C is a streamline, so no fluid crosses it: u.n=0 on C. The source lies inside C, so outside C phi is harmonic, grad phi -> (U,0) at infinity, and normal velocity vanishes on C. These are the conditions for irrotational flow past a rigid body occupying the region inside C. The body has nose (-a,0) and extends to x=+infinity.

**Width.** On C the upper half has y=a(pi-theta), and x->+infinity only as theta->0+, so y -> pi a; the lower half has theta->2 pi-, y -> -pi a. The width 2a(pi-theta) at a given x increases to 2 pi a.
Cross-check: far downstream the speed is U and all the source flux q flows inside C, so width = q/U = 2 pi a.

## Final answers
phi = Ux + (q/2pi) ln r; unique stagnation point (-a,0); psi = Uy + Ua theta; body r = a(pi-theta)/sin(theta), i.e. y = a(pi-theta); width -> 2 pi a.

## Check output
```
phi harmonic off origin; flux out of circle = q
stagnation points: [{x: -a, y: 0}]
streamfunction: ok
x near nose: -a + a*s**2/3 + O(s**4)
half-width limit: pi*a -> width 2 pi a
x strictly increasing along the upper half of the body: ok
u.n = 0 on the body: ok
start [-10.    0.2]: psi/Ua=3.3216, final y=3.3131, inside body=False
start [-10.   1.]: psi/Ua=4.0419, final y=4.0316, inside body=False
start [-0.0042  0.0091]: psi/Ua=2.0091, final y=2.0041, inside body=True
start [-0.0099  0.0014]: psi/Ua=3.0014, final y=2.9940, inside body=True
ALL CHECKS PASSED
```

Confidence: high.
