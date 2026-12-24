Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/fluid-dynamics/sheet-3/qx12

transcription: ok (compared word for word with 2017-18 sheet 3, page 2, question 7; the doubled "is is" is printed). The head of that sheet (page 1) prints: "Note to students and supervisors: Every answer should include a relevant sketch." So a real sketch is required here.

## Solution
**Pressure.** u = (-Ωy, Ωx, 0) is steady and divergence-free. Each component is linear in x, y, so ∇²u = 0: the viscous term vanishes. Also
(u·∇)u = -Ωy ∂x u + Ωx ∂y u = (-Ω²x, -Ω²y, 0) = -Ω² r e_r.
Navier-Stokes, with gravity -g e_z, becomes

  ∂p/∂r = ρΩ²r,  ∂p/∂θ = 0,  ∂p/∂z = -ρg,

so p = ½ρΩ²r² - ρgz + const.

**Surface.** p = p0 on z = h(r) gives h = Ω²r²/(2g) + C with C = h(0), and p = p0 + ρg(h(r) - z).

**Volume.** If the fluid covers the base (C ≥ 0),
V = ∫_0^a 2πr h dr = πa²C + πΩ²a⁴/(4g), so C = V/(πa²) - Ω²a²/(4g) and

  **h(r) = V/(πa²) + (Ω²/2g)(r² - a²/2)**,
  **p = p0 - ρgz + ρgV/(πa²) + ½ρΩ²(r² - a²/2).**

**Covering the base.** h increases with r, so its minimum is h(0) = C. The base is covered iff C ≥ 0:

  **Ω ≤ Ω_max = (2/a²) sqrt(gV/π).**

At Ω_max the depth vanishes only at the centre, and h(a) = 2V/(πa²), twice the rest depth; the walls are assumed at least this high.
For Ω > Ω_max there is a dry disc r < b with h = Ω²(r²-b²)/(2g) and V = πΩ²(a²-b²)²/(4g), so b² = a² - (2/Ω)sqrt(gV/π) > 0. This confirms that the threshold is sharp.

**Sketch must show:** cross-section of the tank, axis, walls r = a, base z = 0; a parabolic surface with its lowest point on the axis, rest level V/(πa²) crossed at r = a/√2, equal fall at the centre and rise at the wall; the limiting parabola touching the base at r = 0.

## Final answers
As in bold above.

## Check output
full Navier-Stokes (cartesian, mu kept) and div u = 0: ok
p = p0 on z = h, volume = V: ok
h(0)=0 at Omega = 2*sqrt(V)*sqrt(g)/(sqrt(pi)*a**2) ; rim height then 2*V/(pi*a**2)
dry radius b^2 = a^2 - 2 sqrt(gV/pi)/Omega, zero exactly at Omega_max: ok
ALL OK

## Confidence
High.
