Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/q04

Transcription: compared with the print (2025-26 sheet-2.pdf p.1, question 4); ok.

## Solution

For f in C^1([0,1]) (one-sided derivatives at 0 and 1), f and f' are continuous on the closed bounded interval [0,1], so |f|, |f'| and |f| + |f'| are bounded and all the suprema are finite. Write ||h|| = sup_[0,1] |h| for h in C([0,1]). This is a norm: it is >= 0, vanishes only for h = 0, satisfies ||ch|| = |c| ||h||, and |h+k| <= |h| + |k| <= ||h|| + ||k|| pointwise gives the triangle inequality. Then

gamma(f) = ||f||, delta(f) = ||f'||, alpha = gamma + delta.

**(a) Which are norms.**

- gamma is the restriction of the sup norm to a subspace, so it is a norm.
- delta is nonnegative, homogeneous and satisfies the triangle inequality, since f -> f' is linear. But delta(1) = 0 although the constant function 1 is not 0, so delta is not a norm.
- alpha = gamma + delta is nonnegative, homogeneous and subadditive, and alpha(f) = 0 forces gamma(f) = 0, so f = 0. It is a norm.
- beta is nonnegative and beta(cf) = |c| beta(f). For each x, |(f+g)(x)| + |(f+g)'(x)| <= (|f(x)|+|f'(x)|) + (|g(x)|+|g'(x)|) <= beta(f) + beta(g), so beta(f+g) <= beta(f) + beta(g). And beta(f) = 0 forces f = 0. It is a norm.

**Equivalence.** For each x, |f(x)| + |f'(x)| <= gamma(f) + delta(f), so beta <= alpha. Also gamma <= beta and delta <= beta, so alpha <= 2 beta. Hence

beta <= alpha <= 2 beta,

and alpha, beta are Lipschitz equivalent.

gamma is not Lipschitz equivalent to alpha or to beta. Let f_n(x) = x^n, n >= 1. Then gamma(f_n) = 1, while alpha(f_n) = 1 + n and beta(f_n) = 1 + n (|f_n| and |f_n'| are both largest at x = 1). So there is no constant C with alpha <= C gamma or beta <= C gamma. (The inequalities gamma <= beta <= alpha do hold.)

So among alpha, beta, gamma the only Lipschitz equivalent pair of distinct norms is {alpha, beta}.

**(b) C^1_c([0,1]) is a vector space.** f is in C^1_c exactly when f is in C^1([0,1]) and there is eps in (0,1/2) with f = 0 on [0,eps] and on [1-eps,1]. The zero function qualifies. If f, g qualify with eps_1, eps_2 and s, t are real, then sf + tg is C^1 and vanishes on [0,eps] and [1-eps,1] with eps = min(eps_1,eps_2). So C^1_c is a nonempty subset of the vector space C^1([0,1]) closed under linear combinations, i.e. a subspace.

**Norms.** alpha, beta, gamma restrict to norms on the subspace. Now delta is a norm too: if delta(f) = 0 then f' = 0 on [0,1], so f is constant by the mean value theorem, and f(0) = 0 gives f = 0. The other axioms hold as before. So all four are norms.

**Equivalences.** Let f be in C^1_c. By the mean value theorem and f(0) = f(1) = 0, |f(x)| = |f(x) - f(0)| <= x delta(f) and |f(x)| = |f(1) - f(x)| <= (1-x) delta(f). Hence |f(x)| <= min(x,1-x) delta(f) <= delta(f)/2, so gamma(f) <= delta(f)/2. Therefore

delta <= beta <= alpha = gamma + delta <= (3/2) delta,

and alpha, beta, delta are pairwise Lipschitz equivalent.

gamma is not equivalent to any of them. For n >= 1 let

f_n(x) = sin^2(2 pi n (x - 1/4)) for 1/4 <= x <= 3/4, and f_n(x) = 0 otherwise.

On [1/4,3/4] the derivative of the formula is 2 pi n sin(4 pi n (x - 1/4)). At x = 1/4 and x = 3/4 both the formula and this derivative vanish, so f_n is C^1 on [0,1], and it is zero on [0,1/4] and [3/4,1]; thus f_n is in C^1_c. Now gamma(f_n) = 1 (attained at x = 1/4 + 1/(4n), which is at most 1/2), while delta(f_n) = 2 pi n (attained at x = 1/4 + 1/(8n)). So delta <= C gamma is impossible for every constant C, and since alpha, beta >= delta the same holds for alpha and beta.

## Final answers

- (a) alpha, beta, gamma are norms; delta is not (it vanishes on constants). alpha and beta are Lipschitz equivalent (beta <= alpha <= 2 beta); gamma is equivalent to neither (x^n: gamma = 1, alpha = beta = n+1).
- (b) C^1_c is a subspace. All four are now norms; alpha, beta, delta are pairwise Lipschitz equivalent (delta <= beta <= alpha <= (3/2) delta); gamma is not equivalent to any of the other three.

## Check output

```
PASS IB/analysis-ii/sheet-2/q04: (a) alpha,beta,gamma norms, only alpha~beta; (b) all norms, alpha~beta~delta, gamma apart
```

## Confidence and exposure

Confidence: high. Exposure: none.
