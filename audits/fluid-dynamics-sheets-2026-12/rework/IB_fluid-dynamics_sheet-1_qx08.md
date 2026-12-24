Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

transcription: ok (compared word for word with sheet-1.pdf page 2, question 8, rendered at 150 dpi). Conventions printed above the question: water is incompressible and inviscid, densities are constant, and "Every answer should include a relevant sketch".

## Solution

Take the flow as steady, with constant density ρ, no viscosity and no gravity. Let x point towards the wall, at right angles to it. Let p_a be atmospheric pressure.

**Control volume V (fixed).** The water bounded by
- S₁: a cross-section of the jet well upstream, where the flow is uniform, u = U x̂, area A;
- S₂: the free surface;
- S₃: the wetted wall out to a large radius R;
- S₄: the cylindrical surface r = R across the thin layer on the wall, where the flow is radial, parallel to the wall.

The sketch must show the jet, the wall, the spreading layer, V with its outward normals, and the pressure p_a on the free surface.

**Pressure.** On S₂, p = p_a. On S₁ the streamlines are straight and parallel, so ∇p = −ρ(u·∇)u = 0 across the section and p = p_a from the free surface. On S₄ the normal is radial, so the pressure there has no x-component whatever its value.

**Momentum integral, steady flow.**
∫_{∂V} ρu(u·n) dS = −∫_{∂V} p n dS = −∫_{∂V} (p − p_a) n dS, using ∮ n dS = 0.

x-component of the left side:
- S₁: n = −x̂, u·n = −U, contribution −ρU²A.
- S₂, S₃: u·n = 0, contribution 0.
- S₄: u·x̂ → 0 in the thin parallel layer, contribution 0.

x-component of the right side: only S₃ contributes, with n = x̂, giving −F where F = ∫_{S₃}(p − p_a) dS.

So F = ρAU². An inviscid fluid exerts only normal stress, so the force has no component along the wall. F is the force due to the jet, i.e. in excess of the uniform atmospheric pressure, which acts on the wall with or without the jet.

**Number.** With ρ = 1000 kg m⁻³ (not given; the standard value for water),
F = 1000 × 6×10⁻⁴ × 1² = 0.6 N, directed into the wall.

Remark: Bernoulli on the free surface gives outflow speed U, and mass conservation gives layer thickness A/(2πR), which tends to 0 as R grows. Neither is needed for F, but they confirm that the layer is thin. Bernoulli with the stagnation pressure ½ρU² acting over the area A would give the wrong value ½ρAU²: the raised pressure acts over an area larger than A.

## Final answers
F = ρAU² = 0.6 N, normal to the wall and pushing it away from the jet (excess over atmospheric pressure).

## Check output
The last line tests the control-volume law independently: it integrates the wall pressure in the exact two-dimensional free-streamline solution. It is an analogue, not the axisymmetric flow itself.
```
F = rho A U^2 = 0.6 N
momentum balance: F = A*U**2*rho
2D free-streamline wall pressure integral = Q*U*rho (= rho U Q)
```

Confidence: very high.
