Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/fluid-dynamics/sheet-2/qx02

## Transcription
transcription: ok. Compared word for word with sheet-2.pdf page 1 (question 2). Sheet 2, page 1 has no conventions at its head.

## Solution
Axes: x vertically down the wall, y normal to the wall into the fluid; wall y = 0, free surface y = h. Density rho, viscosity mu, nu = mu/rho.

Form of the flow. Steady, uniform thickness, unidirectional: u = (u(y), 0, 0). div u = 0 and (u.grad)u = u d/dx (u(y)) = 0 hold identically. Body force per unit volume (rho g, 0, 0).

Momentum: x: 0 = -p_x + mu u'' + rho g.   y: 0 = -p_y.
So p = p(x). The normal stress at y = h balances the air: -p + 2 mu v_y = -p_a with v = 0, so p(x, h) = p_a, and p = p_a throughout the film. Hence p_x = 0 and mu u'' = -rho g.

Boundary conditions: no slip u(0) = 0. The air exerts only a pressure, so no tangential stress: mu u'(h) = 0.

Integrate: mu u' = rho g (h - y) (constant from u'(h) = 0); u = (rho g/mu)(h y - y^2/2) (constant from u(0) = 0).

  u(y) = (rho g / 2 mu) y (2h - y) = (g / 2 nu) y (2h - y).

Increasing on 0 <= y <= h, semi-parabola, maximum rho g h^2/(2 mu) at the surface.

Flux per unit width: Q = int_0^h u dy = (rho g/2 mu)(h^3 - h^3/3) = rho g h^3/(3 mu) = g h^3/(3 nu).

Check: wall stress mu u'(0) = rho g h = weight of fluid per unit wall area, as it must be with no acceleration. Dimensions of Q: (m s^-2)(m^3)/(m^2 s^-1) = m^2 s^-1.

A sketch is not requested, but a figure showing the wall, axes, gravity and semi-parabolic profile with zero slope at y = h would be natural.

## Final answers
u = rho g y(2h - y)/(2 mu), Q = rho g h^3/(3 mu) = g h^3/(3 nu), down the wall.

## Check output
```
u = -g*rho*y*(-2*h + y)/(2*mu)
Q = g*h**3*rho/(3*mu)
surface speed, wall stress = weight, energy balance: ok
numerical Q 0.3886628571428575 formula 0.38866285714285737
ALL OK
```

## Confidence
Very high.
