Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-3/qx10

**Transcription: ok.** Compared word for word with page 3 of the 2025-26 sheet 3 PDF (150 dpi render). The printed "(⋆)" marker before the question is a difficulty flag, not part of the statement. No conventions are printed at the head of page 1.

## Solution

**Convention.** The sign in the covariant law needs U·U = -c² (otherwise its left side would not vanish on contraction with U_μ while the right side does by antisymmetry). So the metric is diag(-1,1,1,1), U_ν = γ(-c, v), A^μ = (φ/c, A), and F_{μν} = ∂_μA_ν - ∂_νA_μ gives

F^{0i} = -F_{0i} = -(1/c ∂_t A_i + ∂_i φ/c) = E_i/c, F^{i0} = -E_i/c, F^{ij} = ε_{ijk}B_k.

**Part 1.**
- μ=0: F^{0i}U_i = γ E·v/c (F^{00}=0).
- μ=i: F^{i0}U_0 + F^{ij}U_j = (-E_i/c)(-γc) + γ ε_{ijk}v_jB_k = γ(E + v×B)_i. ∎

**Part 2.** U is uniform with |v|<c, so an inertial rest frame S' of the medium exists; there U'^μ = (c,0), U'_ν = (-c,0), j'^μ = (cρ', J'). Then j'^νU'_ν = -c²ρ'. Put

X^μ = j^μ + (j·U)U^μ/c² - σF^{μν}U_ν.

In S': X'^0 = cρ' - ρ'c - 0 = 0 identically (part 1 with v=0), and X'^i = J'_i - σE'_i. Hence Ohm's law in S' holds iff X'^μ = 0. j, U are 4-vectors, F a tensor, σ and j·U scalars, so X is a 4-vector; it vanishes in S' iff it vanishes in every inertial frame. So the covariant equation is equivalent to Ohm's law. ∎

**Part 3.** In the frame where the medium has velocity v, j^μ = (cρ, J). Write K = j·U. By part 1:
- μ=0: cρ + Kγ/c = σγ E·v/c, so Kγ/c² = σγ(E·v)/c² - ρ.
- μ=i: J + (Kγ/c²)v = σγ(E + v×B).

Eliminate K: J = ρv + σγ(E + v×B - (v·E)v/c²). ∎

**Part 4.** K is a scalar equal to -c²ρ' in the rest frame, so ρ'=0 gives K=0 in every frame. The spatial equation becomes

J = σγ(E + v×B),

and the time component gives ρ = σγ(v·E)/c², generally non-zero, which is exactly what cancels the last term of the general formula.

## Final answers
F^{μν}U_ν, covariant law and general current as printed. Neutral in rest frame: **J = σγ(E + v×B)**, with ρ = γσ v·E/c².

## Check output
```
F^{mu nu} from potentials: ok
F^{mu nu}U_nu: ok
general current formula satisfies the covariant law: ok
boosted rest-frame Ohm law, 3 velocities, neutral and charged: ok
```
Confidence: very high.
