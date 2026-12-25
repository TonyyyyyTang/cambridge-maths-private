# IB_markov-chains_sheet-2_qx09 — blind solution

Start with no coupons. Write λ = (√5−1)/2, so λ²+λ=1, 1/λ = φ = (1+√5)/2, and 2λ = 1+λ³ (since λ³−2λ+1=(λ−1)(λ²+λ−1)=0).

## The chain
Let X_t be the number of leftovers after t boxes, X_0=0. **Claim:** up to relabelling the leftovers are (i,i,0) or (i+1,i,0), and X is a Markov chain with
- 0→1 w.p. 1, 1→2 w.p. 1,
- k→k+1 w.p. 1/2 and k→k−2 w.p. 1/2, for k≥2.

Proof by induction on t.
- (0,0,0): any box gives (1,0,0).
- (1,0,0): she buys BC; either prize gives (1,1,0) up to relabelling.
- (i,i,0), i≥1: she buys the box with the missing prize and one of the other two (either, by symmetry). W.p. 1/2 she gets the missing prize, completes a set and has (i−1,i−1,0), i.e. 2i−2 left. W.p. 1/2 she has (i+1,i,0), i.e. 2i+1.
- (i+1,i,0), i≥1: she buys BC. C completes a set leaving (i,i−1,0), i.e. 2i−1; B gives (i+1,i+1,0), i.e. 2i+2.

So the shape persists, the type is determined by the number k, and the law of the next number depends only on k. A set is completed exactly at the steps k→k−2.

## Recurrence
X is irreducible: 0→1→2→3→… reaches every state from 0; from any k≥2, steps of −2 lead to 0 or 1, and 1→2→0.

Put π_0 = λ²/3, π_1 = λ/3, π_k = (2/3)λ^k (k≥2). Check π=πP:
- state 0: ½π_2 = λ²/3 = π_0.
- state 1: π_0+½π_3 = (λ²+λ³)/3 = λ(λ+λ²)/3 = λ/3 = π_1.
- state 2: π_1+½π_4 = (λ+λ⁴)/3 = λ(1+λ³)/3 = 2λ²/3 = π_2.
- state k≥3: ½π_{k−1}+½π_{k+2} = (1/3)λ^{k−1}(1+λ³) = (2/3)λ^k = π_k.
- sum: (λ+λ²)/3 + (2/3)λ²/(1−λ) = 1/3+2/3 = 1, as 1−λ=λ².

An irreducible chain with an invariant distribution is positive recurrent, so X is (positive) recurrent. In particular there are infinitely many completions a.s. (from any k≥2 the number of boxes to the next completion is geometric).

## Leftovers at completion times
Let Y_N be the number of leftovers just after the N-th completion, Y_0=0. From a state k≥2, let J be the number of up-steps before the next down-step: P(J=j)=2^{−(j+1)}, j≥0. The chain then completes from k+J, leaving k+J−2. From 0 or 1 it first moves surely to 2. By the strong Markov property
  Y_{N+1} = (Y_N−2)^+ + J_{N+1},  J_1,J_2,… i.i.d. with the above law, J_{N+1} independent of Y_N.   (*)

**Invariant law.** ν_k=(1−λ)λ^k, k≥0. If Y~ν and S=(Y−2)^+, then P(S=0)=1−λ³, P(S=s)=(1−λ)λ^{s+2} (s≥1), so
 E z^S = 1−λ² + λ²(1−λ)/(1−λz) = (1−λ)[(1+λ)(1−λz)+λ²]/(1−λz) = (1−λ)[(1+λ+λ²) − λ(1+λ)z]/(1−λz) = (1−λ)(2−z)/(1−λz).
Since E z^J = 1/(2−z), S+J has generating function (1−λ)/(1−λz), that of ν. So ν is invariant for Y.

**Convergence in law.** Y is irreducible (0→j in one step for every j; from any k repeated J=0 leads to 0) and aperiodic (P(0→0)=1/2), with invariant law ν. Hence P(Y_N≥n)→ν[n,∞)=λ^n for each n.

**Convergence of the mean.** Let Y'_0~ν be independent of the J's and drive Y' by (*) with the same J's. As y↦(y−2)^+ is increasing and Y_0=0≤Y'_0, we get Y_N≤Y'_N for all N, and Y'_N~ν. So P(Y_N≥n)≤λ^n for all N, and Σλ^n<∞. By dominated convergence
 E Y_N = Σ_{n≥1}P(Y_N≥n) → Σ_{n≥1}λ^n = λ/(1−λ) = λ/λ² = 1/λ = (1+√5)/2. ∎

(Any fixed starting state y gives the same limit: in the coupling the two processes agree from an a.s. finite time and Y_N ≤ y + Y'_N.)

## Final results
- Chain on {0,1,2,…}: 0→1, 1→2 surely; k→k+1, k→k−2 w.p. ½ each for k≥2. Positive recurrent, π_0=λ²/3, π_1=λ/3, π_k=(2/3)λ^k (k≥2).
- Leftovers at completions: limit law ν_k=(1−λ)λ^k, λ=(√5−1)/2; E Y_N → (1+√5)/2.

## Check output
```
0 {1: 1.0}
1 {2: 1.0}
2 {0: 0.5, 3: 0.5}
3 {1: 0.501, 4: 0.499}
4 {2: 0.5, 5: 0.5}
batch-means s.e. 0.00474258998394392
simulated mean leftovers at completions 1.61001086001086 phi 1.618033988749895
E Y_N, N=1,2,5,20,100,400: [1.0, 1.25, 1.4970703125, 1.6153982831, 1.6180339883, 1.6180339887]
invariant distribution ok; ALL PASSED
```
Direct simulation of A,B,C counts under the policy, the exact law of Y_N, and invariance of π all agree.

Confidence: high. No problem with the statement; the start is taken to be an empty stock.
