Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-3/qx27 (original question 10, page 3)

## Transcription
transcription: ok. Compared word for word with page 3 at 150 dpi. The sheet prints "⟨Z⟩ = nμ and Var Z = nσ²"
with lower-case n although the number of variables is N; the packet reproduces this faithfully. It is a misprint in the source: n is the dummy summation index.
Convention (page 1 heading): f~(k) = ∫ f(x) e^{-ikx} dx, so f(x) = (1/2π) ∫ f~(k) e^{ikx} dk.

## Solution
**1. Moments.** f ≥ 0 and ∫f = 1, so f~(0) = ∫ f dx = 1. Suppose ⟨|X|^n⟩ < ∞ (needed for ⟨X^n⟩ to exist).
Then ⟨|X|^m⟩ < ∞ for m ≤ n, as |x|^m ≤ 1+|x|^n. If f~^(m)(k) = ∫ (-ix)^m f e^{-ikx} dx for some m < n (true for m=0), then
the difference quotient has integrand (-ix)^m f e^{-ikx}(e^{-ihx}-1)/h, bounded by |x|^{m+1} f since |e^{-iθ}-1| ≤ |θ|,
and integrable; dominated convergence gives the formula for m+1. By induction it holds for m = n, and at k=0
f~^(n)(0) = (-i)^n ⟨X^n⟩. Multiply by i^n: i^n(-i)^n = 1, so ⟨X^n⟩ = i^n f~^(n)(0).

**2. Density of a sum.** By independence the joint density is f1(x1) f2(x2), so
P(Z ≤ z) = ∫∫ f1(x1) f2(x2) H(z-x1-x2) dx1 dx2. Differentiating in z with H' = δ gives the stated g(z).
Without delta functions: substituting x2 = w-x1 in the inner integral and interchanging (non-negative integrand),
P(Z ≤ z) = ∫_{-∞}^z [∫ f1(x1) f2(w-x1) dx1] dw, so g(w) = ∫ f1(x1) f2(w-x1) dx1 is a density of Z, and this is
exactly what the delta function gives when the x2 integral is done.

**3. Transform.** g~(k) = ∫∫∫ f1 f2 δ(z-x1-x2) e^{-ikz} dz dx1 dx2 = ∫∫ f1(x1) f2(x2) e^{-ik(x1+x2)} dx1 dx2 = f1~(k) f2~(k).
The interchange is Fubini: the integrand is bounded in modulus by f1 f2, of integral 1.

**4. N variables.** Let Z_m = X1+...+Xm. Claim: Z_m has a density with transform f~^m. True for m=1. If true for m, then
Z_m is independent of X_{m+1} (it is a function of X1..Xm only), so parts 2 and 3 give transform f~^m · f~ = f~^{m+1}.
So h~ = f~^N, and the inversion theorem gives h(z) = ∫ dk/(2π) e^{ikz} [f~(k)]^N.
(Inversion is pointwise where h is regular enough; at a jump of h the integral, as a principal value, gives the mean of the one-sided limits.)

**5. Mean and variance.** The second moment is finite. f~(0)=1, f~'(0) = -iμ, f~''(0) = -⟨X²⟩ = -(σ²+μ²).
Also ⟨Z²⟩ < ∞ since Z² ≤ N ΣX_n², so part 1 applies to Z.
h~' = N f~^{N-1} f~', so h~'(0) = -iNμ and ⟨Z⟩ = i h~'(0) = Nμ.
h~'' = N(N-1) f~^{N-2} f~'^2 + N f~^{N-1} f~'' (first term absent when N=1), so h~''(0) = -N(N-1)μ² - N(σ²+μ²) = -N²μ² - Nσ².
⟨Z²⟩ = -h~''(0) = N²μ² + Nσ², so Var Z = N²μ² + Nσ² - N²μ² = Nσ².

## Final answers
f~(0)=1; ⟨X^n⟩ = i^n f~^(n)(0); g~ = f1~ f2~; h~ = f~^N; ⟨Z⟩ = Nμ, Var Z = Nσ² (the printed n is N).

## Check output
```
moments n=0..4 ok: exp(2) on x>0
moments n=0..4 ok: asymmetric 2x on (0,1)
distribution function of X1+X2 and product of transforms ok
inversion formula for h ok (gamma, Irwin-Hall)
<Z> = N*mu ; Var Z = N*sigma**2
ALL OK
```

## Confidence
High.

## Exposure before freezing
The unit's own folder was not opened. The git log shown automatically in the session context contained the commit subject
"qx27 and qx28 (first + blind solve agreed; misprint n for N recorded in qx27; checks pass)". The misprint is plain on the page.
