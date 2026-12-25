# IB_statistics_sheet-1_qx13 — blind solution

**Interpretation.** (Original page read; the packet is a faithful copy.) X takes values in Rⁿ, T = T(X) is a (measurable) statistic in R^k, and for each θ ∈ Θ both X and T have Lebesgue densities f_X(·;θ), f_T(·;θ). T is *sufficient* for θ if the conditional distribution of X given T does not depend on θ: there is one kernel K(t, A) with

P_θ(X ∈ A, T ∈ C) = ∫_C K(t,A) f_T(t;θ) dt for all A, C, θ.  (*)

**Theorem.** T is sufficient iff there are functions g, h ≥ 0 with, for each θ, f_X(x;θ) = g(T(x), θ) h(x) for (almost) all x.

Densities are only defined up to null sets, so "almost all" is unavoidable.

## 1. The calculation in the regular case
Suppose x ↔ (t, y), t = T(x), is a smooth bijective change of variables with Jacobian J(t,y) = |∂x/∂(t,y)|. Then (T,Y) has density f_X(x(t,y);θ) J(t,y), f_T(t;θ) = ∫ f_X(x(t,y);θ) J(t,y) dy, and given T = t (with f_T(t;θ) > 0), X = x(t,Y) where Y has density

f_{Y|T}(y|t;θ) = f_X(x(t,y);θ) J(t,y) / f_T(t;θ).  (1)

(⇐) If f_X = g(T(x),θ)h(x), then f_T(t;θ) = g(t,θ)∫h(x(t,y))J(t,y)dy, and in (1) g cancels:
f_{Y|T}(y|t;θ) = h(x(t,y))J(t,y)/∫h(x(t,y′))J(t,y′)dy′, free of θ. So T is sufficient.

(⇒) If T is sufficient, (1) is a function κ(y|t) free of θ, so f_X(x;θ) = f_T(T(x);θ)·κ(y(x)|T(x))/J(T(x),y(x)), which is of the form g(T(x),θ)h(x) with g = f_T. (Where f_T(t;θ) = 0, (1) is not defined, but there f_X = 0 for almost all y and the equation still holds.)

## 2. Proof without regularity assumptions
**Lemma (countable cover).** Let S_θ ⊂ R^k (θ ∈ Θ) be measurable. There are θ₁, θ₂, … with |S_θ \ ∪_i S_{θ_i}| = 0 for every θ (|·| Lebesgue measure).
*Proof.* Let μ be a probability measure with the same null sets as Lebesgue measure, e.g. N(0, I). Let s be the supremum of μ(∪_{θ∈D}S_θ) over countable D. It is attained: take the union D of countable sets D_n with values tending to s. If μ(S_θ \ ∪_D S) > 0 for some θ, then D ∪ {θ} exceeds s, a contradiction. □

**(⇐)** Let f_X(x;θ) = g(T(x),θ)h(x). For each θ let K_θ(t,A) be a regular conditional distribution of X given T = t under P_θ (it exists because X is Rⁿ-valued). Let S_θ = {t : g(t,θ) > 0}. Then P_θ(T ∈ S_θ) = 1, because f_X(x;θ) = 0 where g(T(x),θ) = 0.

*Claim.* K_θ serves as conditional distribution under θ′ on S_θ ∩ S_θ′. Let C ⊂ S_θ ∩ S_θ′ and r(t) = g(t,θ′)/g(t,θ). On {T(x) ∈ C}, f_X(x;θ′) = r(T(x)) f_X(x;θ), so for every A

P_θ′(X∈A, T∈C) = E_θ[r(T)1_C(T)1_A(X)] = E_θ[r(T)1_C(T)K_θ(T,A)] = E_θ′[1_C(T)K_θ(T,A)].  ✓

Choose θ₁, θ₂, … by the Lemma and define K(t,A) = K_{θ_i}(t,A) for t ∈ S_{θ_i} \ ∪_{j<i}S_{θ_j}, and K(t,·) = a fixed probability measure for t outside ∪S_{θ_i}. K does not involve θ. For any θ, T lies P_θ-almost surely in S_θ, and in ∪S_{θ_i}, since S_θ \ ∪S_{θ_i} is Lebesgue-null and T has a density. Splitting C over the pieces S_θ ∩ (S_{θ_i} \ ∪_{j<i}S_{θ_j}) and applying the claim to each gives (*). So T is sufficient.

**(⇒)** Let (*) hold with K free of θ. Apply the Lemma to S_θ = {t : f_T(t;θ) > 0} to get θ₁, θ₂, … (repeat terms if necessary) and put

f*(x) = Σ_i 2^{−i} f_X(x;θ_i), f*_T(t) = Σ_i 2^{−i} f_T(t;θ_i),

the densities of X and T under P* = Σ2^{−i}P_{θ_i}. Averaging (*) shows that K is also the conditional distribution of X given T under P*. Let r(t,θ) = f_T(t;θ)/f*_T(t) where f*_T(t) > 0 and 0 elsewhere. By the Lemma, f_T(t;θ) = r(t,θ)f*_T(t) for almost all t. So for every A

P_θ(X∈A) = ∫K(t,A) f_T(t;θ)dt = ∫K(t,A) r(t,θ) f*_T(t)dt = E*[K(T,A) r(T,θ)] = E*[1_A(X) r(T,θ)] = ∫_A r(T(x),θ) f*(x) dx.

As A is arbitrary, f_X(x;θ) = r(T(x),θ) f*(x) for almost all x: the factorisation with g = r, h = f*. Equivalently, with g = f_T,

f_X(x;θ) = f_T(T(x);θ) · f*(x)/f*_T(T(x)) (second factor read as 0 where f*_T(T(x)) = 0, a P*-null set of x),

which is the relation of section 1. ∎

## Final results
- T sufficient ⇔ f_X(x;θ) = g(T(x),θ)h(x) (a.e. x, each θ); one may take g = f_T.
- Conditional law given T = t: density ∝ h on {T(x) = t} (regular case).

## Check output
Tests on examples only (ratio f_X/f_T(T) for N(θ,1)² and Exp(θ)² with T = sum; dependence on θ for the non-sufficient T = X₁; simulated conditional law for U[0,θ]² given max, θ = 1 and 1.7):
```
exp(-x**2/4 + x*y/2 - y**2/4)/sqrt(pi) | 1/(xp + yp)
[[0.4993 0.3007 0.5004]
 [0.5    0.3006 0.5004]]
OK
```
Confidence: high.
