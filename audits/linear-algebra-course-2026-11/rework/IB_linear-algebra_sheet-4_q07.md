Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-4/q07

Transcription against the printed page 1: ok. (The print runs (i) and (ii) as plain lines; the packet sets them as a list. No change of wording.)

## Solution

V is a finite dimensional real or complex inner product space; "unitary" means β*β = ι (orthogonal in the real case). I use the spectral theorem: a self-adjoint endomorphism has an orthonormal basis of eigenvectors, with real eigenvalues. If V = 0 everything is trivial.

**Eigenvalues.** If α is positive definite and αv = λv with v ≠ 0, then λ|v|² = <αv,v> > 0, so λ > 0.

**(i) Existence.** Let e_1,...,e_n be an orthonormal basis with αe_i = λ_i e_i, λ_i > 0. Define γ by γe_i = √λ_i e_i. Then γ²e_i = λ_i e_i, so γ² = α. The matrix of γ in an orthonormal basis is real and diagonal, so γ is self-adjoint. For x = Σx_i e_i ≠ 0, <γx,x> = Σ√λ_i |x_i|² > 0. So γ is a positive definite square root of α.

**Uniqueness.** Let δ be any positive definite endomorphism with δ² = α. By the spectral theorem V is the direct sum of the eigenspaces E_δ(μ), over the distinct eigenvalues μ of δ, and every μ > 0. If δv = μv then αv = μ²v, so E_δ(μ) ⊆ E_α(μ²). The numbers μ² are distinct, because the μ are distinct and positive. Now
dim V = Σ_μ dim E_δ(μ) ≤ Σ_μ dim E_α(μ²) ≤ dim V,
the last step because eigenspaces of α for distinct eigenvalues form a direct sum. So equality holds throughout: E_δ(μ) = E_α(μ²) for each μ, and the μ² are all the eigenvalues of α. Hence on each eigenspace E_α(λ), δ is multiplication by √λ. As V is the direct sum of these eigenspaces, δ is determined by α, so δ = γ.

**(ii)** Let α be invertible. Then (α*α)* = α*α** = α*α, so α*α is self-adjoint. For x ≠ 0, <α*αx,x> = <αx,αx> = |αx|² > 0, since αx ≠ 0. So α*α is positive definite. By (i) it has a positive definite square root γ, with γ² = α*α.

γ is invertible, since γx = 0 with x ≠ 0 would give <γx,x> = 0. Put β = αγ^{-1}, so α = βγ. Since γ* = γ, also (γ^{-1})* = (γ*)^{-1} = γ^{-1}. Therefore
β*β = γ^{-1}α*αγ^{-1} = γ^{-1}γ²γ^{-1} = ι,
so β is unitary (V is finite dimensional, so β*β = ι also gives ββ* = ι). QED

Remark (not asked): the factorisation is unique. If α = βγ with β unitary and γ positive definite then α*α = γβ*βγ = γ², so γ is the root in (i), and β = αγ^{-1}.

## Final answers

- (i) The unique positive definite root acts as √λ on each eigenspace E_α(λ).
- (ii) γ = (α*α)^{1/2}, β = αγ^{-1}.

## Check output

`IB_linear-algebra_sheet-4_q07_check.py`:

```
PASS: 238 real/complex polar factorisations and square roots verified, plus exact example
```

## Confidence

High.

## Exposure

none
