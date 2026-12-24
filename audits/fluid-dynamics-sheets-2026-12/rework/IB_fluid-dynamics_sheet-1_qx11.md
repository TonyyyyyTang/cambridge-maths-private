Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/fluid-dynamics/sheet-1/qx11

## Transcription
transcription: ok. Compared word for word with sheet-1.pdf page 2 (question 11), including the speed 1 m s^{-1} and the hint.
Conventions printed above question 8 on the same page: water is to be taken as incompressible and inviscid; "Every answer should include a relevant sketch". So a figure is requested here.

## Solution
Frame. In the frame of the river the flow is unsteady (the arm moves through it), so the steady Bernoulli theorem does not apply. Work in the frame of the punt and arm. There the arm is at rest and the water approaches at speed U = 1 m/s (the speed of the punt relative to the water), and the flow is taken to be steady. Water: inviscid, incompressible, density rho, gravity g downwards, chi = rho g z.

Bernoulli. Steady Euler: grad(p + rho u^2/2 + rho g z) = rho u x omega; the dot product with u gives u.grad H = 0, so H = p + rho u^2/2 + rho g z is constant along a streamline.

Surface streamline. The surface is steady, so u.n = 0 on it: a streamline starting on the surface stays on it. On it p = p_a (air pressure constant, surface tension neglected). Far upstream: speed U, height z = 0 (undisturbed level). At a surface point of height zeta and speed q:
  p_a + rho U^2/2 = p_a + rho q^2/2 + rho g zeta,  so  zeta = (U^2 - q^2)/(2g) <= U^2/(2g).

The bound holds at every point of a surface streamline coming from upstream, with equality exactly where q = 0.

Attained. Take the arm vertical and symmetric about the vertical plane through its axis along the stream. The surface streamline in that plane runs to the front of the arm. At the contact point the velocity has no sideways component (symmetry), no component into the arm (no penetration) and is tangent to the free surface; unless the surface is itself vertical there, the velocity is zero. So the front contact point is a stagnation point and the bound is attained there.

Number. zeta_max = U^2/(2g) = 1/(2 x 9.81) = 0.051 m, about 5 cm. Independent of rho and the arm's thickness.

Neglected: surface tension, viscosity, spray and unsteady waves.

## Sketch must show
Side view in the punt's frame: arm hanging vertically, undisturbed level z = 0 far upstream with arrow U, surface streamline rising to a stagnation point at the front of the arm, height U^2/2g marked, p = p_a on the surface.

## Final answer
Maximum rise U^2/(2g) = 0.051 m, about 5 cm.

## Check output
```
zeta(q) = (U**2 - q**2)/(2*g) ; maximum at q = 0: U**2/(2*g)
g = 981/100 : rise = 50/981 = 0.050968 m
g = 10 : rise = 1/20 = 0.050000 m
numerical maximum: 0.050968399590696385 at speed 5.526022037850897e-06
ALL OK
```

## Confidence
High.
