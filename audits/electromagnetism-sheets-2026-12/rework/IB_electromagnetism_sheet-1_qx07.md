Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-1/qx07

transcription: ok (packet compared word for word with question 7 on page 1; the sheet head carries no conventions).

## Solution

Put the disc in z = 0 with centre at the origin, and let z be the signed coordinate on the axis (the distance is |z|).

**Potential.** A point of the disc at radius r is at distance sqrt(r^2 + z^2) from (0,0,z). With Phi -> 0 at infinity,

Phi(z) = (1/(4 pi eps_0)) int_0^a sigma 2 pi r dr / sqrt(r^2 + z^2) = (sigma/(2 eps_0)) [sqrt(r^2 + z^2)]_0^a = (sigma/(2 eps_0)) (sqrt(a^2 + z^2) - |z|).

**Field.** The charge is unchanged by rotation about the axis, so on the axis E has no transverse component. The axial component is minus the derivative of Phi along the axis, so knowing Phi on the axis is enough. For z != 0

E_z = -dPhi/dz = (sigma/(2 eps_0)) ( sgn(z) - z/sqrt(a^2 + z^2) ).

For z > 0: E_z = (sigma/(2 eps_0))(1 - z/sqrt(a^2 + z^2)); E_z is odd in z.

**Discontinuity.** As z -> 0+, E_z -> sigma/(2 eps_0); as z -> 0-, E_z -> -sigma/(2 eps_0). The jump is sigma/eps_0, as expected at a surface charge.

**Far field.** For |z| >> a, z/sqrt(a^2+z^2) = sgn(z)(1 + a^2/z^2)^{-1/2} = sgn(z)(1 - a^2/(2z^2) + O(a^4/z^4)). So

E_z = sgn(z) sigma a^2/(4 eps_0 z^2) (1 + O(a^2/z^2)) = sgn(z) Q/(4 pi eps_0 z^2) (1 + O(a^2/z^2)), Q = pi a^2 sigma.

This is the field of a point charge Q (the total charge of the disc) at the centre, directed away from it for Q > 0. The first relative correction is -3a^2/(4z^2).

## Final answers

- Phi = (sigma/(2 eps_0))(sqrt(z^2 + a^2) - |z|)
- E = (sigma/(2 eps_0))(sgn z - z/sqrt(z^2 + a^2)) z-hat
- jump in E_z at the centre: sigma/eps_0
- far field: Q/(4 pi eps_0 z^2) away from the disc, Q = pi a^2 sigma

## Check output

```
potential: ok
field = -dPhi/dz: ok
discontinuity sigma/eps0: ok
far field: E/(Q/4 pi eps0 z^2) = 1 - 3a^2/(4z^2) + ...: ok
direct Coulomb integration, both sides of the disc, transverse field 0: ok
```

Confidence: very high.
