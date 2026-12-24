Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/fluid-dynamics/sheet-3/qx05

transcription: ok (compared word for word with 2025-26 sheet 3, page 1, question 5; the head of that sheet prints no conventions).

## Solution
**Kinematics.** Put z = 0 at the base and s = A2/A1. The surface in tube 2 is at z2 = h + ζ. Incompressibility fixes the total volume, so the surface in tube 1 is at z1 = h - sζ. In each long uniform tube the flow is vertical and uniform over the section; ∂w/∂z = 0 gives w = w(t), and the kinematic condition at the surface gives

  w2 = ζ',  w1 = -sζ'.

**Potential.** The flow is started from rest in an inviscid fluid, so it is irrotational: u = ∇φ. Take φ2 = ζ' z and φ1 = -sζ' z. Both must be branches of one potential. The change of φ through the connecting tube is ∫u·dl, of order (A2 ζ'/A_b) L_b, where A_b, L_b are its area and length. This is negligible against hζ' because A_b is large and L_b short. So φ may be taken as the same function of time, chosen 0, throughout the base. This is where "short tube of large cross-section" is used.

**Unsteady Bernoulli.** Throughout the fluid ∂φ/∂t + |u|²/2 + p/ρ + gz = F(t), with ∂/∂t at fixed z. Both surfaces have p = p0:

  tube 2: ζ''(h+ζ) + ½ζ'² + g(h+ζ) = F - p0/ρ
  tube 1: -sζ''(h-sζ) + ½s²ζ'² + g(h-sζ) = F - p0/ρ.

Subtract:

  ζ''[(1+s)h + (1-s²)ζ] + ½(1-s²)ζ'² + g(1+s)ζ = 0.

Divide by 1+s > 0 and put r = 1-s:

  **(h + rζ)ζ'' + (r/2)ζ'² + gζ = 0,  r = 1 - A2/A1.**  ∎

**Energy cross-check.** KE + PE relative to equilibrium is ½ρA2(1+s)[(h+rζ)ζ'² + gζ²], whose time derivative is ρA2(1+s)ζ' times the left side.
**Range.** Both tubes stay wetted when -h < ζ < h/s, and there h + rζ > 0 (ends sh and h/s), so the equation is regular.
A sketch is not demanded by this source sheet.

## Final answer
The printed equation, derived.

## Check output
Bernoulli difference = (1+A2/A1) * target: ok
dE/dt = A2(1+A2/A1) zeta' * target: ok
A1=3 A2=1 amp=0.001: energy drift 1.3e-09, period 2.00607, range [-0.0010,0.0010]
A1=3 A2=1 amp=0.5: energy drift 9.2e-11, period 1.99175, range [-0.5000,0.5000]
A1=1 A2=3 amp=0.2: energy drift 1.0e-10, period 1.98520, range [-0.2000,0.2000]
A1=1 A2=1 amp=0.5: energy drift 9.1e-11, period 2.00607, range [-0.5000,0.5000]
small-amplitude period 2 pi sqrt(h/g) = 2.00607
ALL OK

## Confidence
High (Bernoulli and energy routes agree; numerical solutions conserve the energy).
