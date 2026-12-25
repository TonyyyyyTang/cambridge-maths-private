# IB/statistics/sheet-1/qx01 — blind rework

The original page (sheet 1, page 1, question 1) agrees with the packet. The question is an instruction to be tested orally on a separate sheet, which neither the packet nor the example sheet contains. There is no mathematical claim to prove and no unique answer. Below is what a student should be able to state and derive. The choice of distributions is mine; parametrisations differ between texts, so each is stated. Write q = 1 − p.

## Discrete distributions

| Distribution | pmf | mean | variance | mgf |
|---|---|---|---|---|
| Bernoulli(p) = Bin(1,p) | p^x q^{1−x}, x = 0,1 | p | pq | q + pe^t |
| Bin(n,p) | C(n,x) p^x q^{n−x}, x = 0..n | np | npq | (q + pe^t)^n |
| Geom(p), number of trials to first success | p q^{x−1}, x = 1,2,... | 1/p | q/p² | pe^t/(1 − qe^t), qe^t < 1 |
| NegBin(r,p), trials to r-th success | C(x−1,r−1) p^r q^{x−r}, x = r,r+1,... | r/p | rq/p² | (pe^t/(1 − qe^t))^r |
| Poisson(λ) | e^{−λ}λ^x/x!, x = 0,1,... | λ | λ | exp(λ(e^t − 1)) |
| Multinomial(n; p_1..p_k) | n!/(x_1!...x_k!) Π p_i^{x_i}, Σx_i = n | np_i | np_i(1−p_i); cov(X_i,X_j) = −np_ip_j | (Σ p_i e^{t_i})^n |

If the geometric counts failures before the first success, its mean is q/p, its variance is still q/p² and its support starts at 0.

## Continuous distributions

| Distribution | pdf | mean | variance | mgf |
|---|---|---|---|---|
| Unif(a,b) | 1/(b−a) on (a,b) | (a+b)/2 | (b−a)²/12 | (e^{bt} − e^{at})/((b−a)t) |
| Exp(λ), rate λ | λe^{−λx}, x > 0 | 1/λ | 1/λ² | λ/(λ−t), t < λ |
| Γ(α,λ), rate λ | λ^α x^{α−1} e^{−λx}/Γ(α), x > 0 | α/λ | α/λ² | (λ/(λ−t))^α, t < λ |
| Beta(a,b) | Γ(a+b)/(Γ(a)Γ(b)) x^{a−1}(1−x)^{b−1}, 0<x<1 | a/(a+b) | ab/((a+b)²(a+b+1)) | no elementary form |
| N(μ,σ²) | (2πσ²)^{−1/2} exp(−(x−μ)²/2σ²) | μ | σ² | exp(μt + σ²t²/2) |
| N_k(μ,Σ), Σ nonsingular | (2π)^{−k/2}(det Σ)^{−1/2} exp(−½(x−μ)ᵀΣ^{−1}(x−μ)) | μ | Σ | exp(tᵀμ + ½tᵀΣt) |
| χ²_k = Γ(k/2,1/2) | x^{k/2−1}e^{−x/2}/(2^{k/2}Γ(k/2)), x > 0 | k | 2k | (1−2t)^{−k/2}, t < ½ |
| t_k | Γ((k+1)/2)/(√(kπ)Γ(k/2)) (1+x²/k)^{−(k+1)/2} | 0 (k > 1) | k/(k−2) (k > 2) | none for t ≠ 0 |
| F_{m,n} | [Γ((m+n)/2)/(Γ(m/2)Γ(n/2))] (m/n)^{m/2} x^{m/2−1}(1+mx/n)^{−(m+n)/2}, x > 0 | n/(n−2) (n > 2) | 2n²(m+n−2)/(m(n−2)²(n−4)) (n > 4) | none for t > 0 |

t_1 is the Cauchy distribution, which has no mean.

## Derivations
- **Binomial, negative binomial.** They are sums of n independent Bernoulli variables and of r independent geometric variables, so means and variances add and mgfs multiply.
- **Geometric.** M(t) = Σ_{x≥1} p e^{tx}q^{x−1} = pe^t/(1 − qe^t); differentiate at 0.
- **Poisson.** M(t) = e^{−λ}Σ(λe^t)^x/x! = exp(λ(e^t − 1)). Then M'(0) = λ and M''(0) = λ + λ².
- **Multinomial.** X_i ~ Bin(n,p_i) and X_i + X_j ~ Bin(n, p_i+p_j). So 2cov = n(p_i+p_j)(1−p_i−p_j) − np_i(1−p_i) − np_j(1−p_j) = −2np_ip_j.
- **Gamma.** ∫₀^∞ x^{s−1}e^{−cx}dx = Γ(s)/c^s gives M(t) = (λ/(λ−t))^α and E X^k = Γ(α+k)/(Γ(α)λ^k). The exponential is α = 1.
- **Beta.** E X^k = Γ(a+k)Γ(a+b)/(Γ(a)Γ(a+b+k)), so E X = a/(a+b) and E X² = a(a+1)/((a+b)(a+b+1)); subtract the square of the mean.
- **Normal.** Completing the square, tx − x²/2 = t²/2 − (x−t)²/2, gives M_Z(t) = e^{t²/2}; then X = μ + σZ.
- **χ².** For Z ~ N(0,1), E e^{tZ²} = (1−2t)^{−1/2} for t < ½, the mgf of Γ(½,½). Multiply k of these.
- **t and F.** t_k is the law of Z/√(Y/k) with Z ~ N(0,1) and Y ~ χ²_k independent. By symmetry its mean is 0 for k > 1, and its variance is k E(1/Y) = k/(k−2), using E Y^{−1} = 1/(k−2) from the gamma moment formula. F_{m,n} is the law of (U/m)/(W/n) with U ~ χ²_m and W ~ χ²_n independent. Its mean is n/(n−2), and E F² = (n²/m²)·m(m+2)/((n−2)(n−4)) gives the variance.

## Relations worth knowing
- Independent sums: Bin(m,p) + Bin(n,p) = Bin(m+n,p); Poisson(λ) + Poisson(μ) = Poisson(λ+μ); Γ(α,λ) + Γ(β,λ) = Γ(α+β,λ); χ²_m + χ²_n = χ²_{m+n}; N(μ₁,σ₁²) + N(μ₂,σ₂²) = N(μ₁+μ₂, σ₁²+σ₂²).
- Scaling: if X ~ Γ(α,λ) then cX ~ Γ(α,λ/c) for c > 0, so 2λX ~ χ²_{2α} when 2α is an integer.
- If X ~ Γ(a,λ) and Y ~ Γ(b,λ) are independent, X/(X+Y) ~ Beta(a,b), independent of X+Y. Unif(0,1) = Beta(1,1).
- −log(1−U)/λ ~ Exp(λ) for U ~ Unif(0,1). The exponential and geometric distributions are memoryless.
- t_k² = F_{1,k}; t_k → N(0,1) as k → ∞; Bin(n,λ/n) → Poisson(λ); (Bin(n,p) − np)/√(npq) → N(0,1).

## Final results
- The question has no single mathematical answer; the tables, derivations and relations above are a complete reference for the usual IB distributions.
- Points most easily confused: the rate parametrisation of Exp and Γ, geometric on trials versus failures, χ²_k = Γ(k/2,1/2), and the existence of moments for t and F.

## Check output
The scripts check normalisation, mean, variance and mgf by summation or quadrature, and five relations by simulation (Kolmogorov–Smirnov p-values). The multivariate normal row and the limit statements are not checked numerically.
```
Bin ok
Geom ok
NegBin r=3 ok
Poisson ok
Multinomial cov ok
Uniform(1,4) ok
Exp ok
Gamma ok
Beta ok
Normal ok
chi2_5 ok
t_7 ok
F_4,11 ok
{'-log(1-U)/L ~ Exp': 0.61, 'sum Z^2 ~ chi2_4': 0.027, 't_5': 0.159, 'F_3,6': 0.509, 'Gamma ratio ~ Beta': 0.715}
ALL OK
```

## Confidence
High for the tabulated facts; medium for coverage, because the course sheet itself was not available.
