# IB_analysis-ii_sheet-1_q16 — blind solution

**(i)** φ(x)=dist(x,2Z)=min_{k∈Z}|x−2k|: both sides have period 2, and for |x|≤1 the nearest even integer is 0, as |x−2k|≥2|k|−|x|≥1≥|x| for k≠0. For every k, φ(s)≤|s−2k|≤|s−t|+|t−2k|; minimising over k gives φ(s)≤|s−t|+φ(t). Exchange s and t: |φ(s)−φ(t)|≤|s−t|. In particular φ is continuous, and 0≤φ≤1.

**(ii)** |(3/4)^n φ(4^n x)|≤(3/4)^n and Σ(3/4)^n=4<∞. By the Weierstrass M-test the series converges absolutely for each x, and uniformly on R. Each partial sum is continuous (by (i)), so the uniform limit f is continuous.

**(iii)** *The sign can be chosen.* The open interval (4^m x−½, 4^m x+½) has length 1, so contains at most one integer. Hence at least one of the open intervals between 4^m x and 4^m x±½ contains no integer. ("Between" means strictly between; an endpoint may be an integer.) Fix such a sign.

Let γ_n = [φ(4^n(x+δ_m))−φ(4^n x)]/δ_m. The series for f(x+δ_m) and f(x) converge, so
 [f(x+δ_m)−f(x)]/δ_m = Σ_{n≥0}(3/4)^n γ_n.

- n>m: 4^nδ_m=±½4^{n−m}=±2·4^{n−m−1} is an even integer, so γ_n=0 by periodicity.
- n=m: no integer lies strictly between 4^m x and 4^m x+4^mδ_m, so both lie in one interval [k,k+1], k∈Z. There φ is affine with slope +1 (k even) or −1 (k odd). Hence |φ(4^m(x+δ_m))−φ(4^m x)|=4^m|δ_m| and |γ_m|=4^m.
- n<m: by (i), |γ_n|≤4^n.

Therefore
 |[f(x+δ_m)−f(x)]/δ_m| ≥ (3/4)^m4^m − Σ_{n=0}^{m−1}(3/4)^n4^n = 3^m − (3^m−1)/2 = ½(3^m+1). ∎

**Conclusion.** δ_m≠0 and δ_m→0. If f were differentiable at x, the quotients [f(x+δ_m)−f(x)]/δ_m would converge to f'(x), hence be bounded; but their absolute values are ≥½(3^m+1)→∞. So f is not differentiable at x. As x was arbitrary, f is continuous on R and nowhere differentiable. ∎

## Final results
- φ is 1-Lipschitz; the series converges uniformly, f is continuous.
- |difference quotient| ≥ ½(3^m+1); f is nowhere differentiable.

## Check output (exact rational arithmetic; many x including integers/4^j, m=1..8)
```
min of |quotient|/((3^m+1)/2) = 1 ; ALL PASSED
```
The bound is attained, so the constant is right. Confidence: high. No problem with the statement.
