# IB/analysis-ii/sheet-2/qx87 — blind rework

Original page (question 15) inspected: the packet matches it. The powers A^r and the products only make sense for square matrices, so m = n is assumed; A⁰ = I.

**Preliminaries.** ‖A‖ = sup{|Ax| : |x| ≤ 1}, so |Ax| ≤ ‖A‖|x|. Then |ABx| ≤ ‖A‖‖B‖|x|, so ‖AB‖ ≤ ‖A‖‖B‖, and by induction ‖A^r‖ ≤ ‖A‖^r (with ‖I‖ = 1 for r = 0). The space L(Rⁿ,Rⁿ) is complete in this norm. Indeed, if (T_k) is Cauchy then |T_kx − T_lx| ≤ ‖T_k−T_l‖|x|, so T_kx converges for each x to some Tx; T is linear. Given ε > 0, choose K with ‖T_k−T_l‖ ≤ ε for k, l ≥ K; letting l → ∞, |T_kx − Tx| ≤ ε|x|, so ‖T_k − T‖ ≤ ε for k ≥ K.

**(i)** Let S_N(A) = Σ_{r=0}^N A^r/r!. For M < N,
‖S_N(A) − S_M(A)‖ ≤ Σ_{r=M+1}^N ‖A‖^r/r!,
which tends to 0 as M, N → ∞ because the real series for e^{‖A‖} converges. So (S_N(A)) is Cauchy, hence convergent in operator norm to an element of L(Rⁿ,Rⁿ), called exp A. Also ‖exp A‖ ≤ e^{‖A‖}. ∎

**(ii)** Let AB = BA and write a = ‖A‖, b = ‖B‖. Because A and B commute the binomial theorem holds, and
S_N(A+B) = Σ_{k≤N} (1/k!) Σ_{r+s=k} [k!/(r!s!)] A^rB^s = Σ_{r+s≤N} A^rB^s/(r!s!).
Also S_N(A)S_N(B) = Σ_{r,s≤N} A^rB^s/(r!s!). Every pair with r+s ≤ N has r, s ≤ N, so
‖S_N(A)S_N(B) − S_N(A+B)‖ ≤ Σ_{r,s≤N, r+s>N} a^rb^s/(r!s!) = S_N(a)S_N(b) − S_N(a+b) → e^a e^b − e^{a+b} = 0.
Finally S_N(A)S_N(B) → exp A exp B, since
‖S_N(A)S_N(B) − exp A exp B‖ ≤ ‖S_N(A) − exp A‖‖S_N(B)‖ + ‖exp A‖‖S_N(B) − exp B‖ → 0
(‖S_N(B)‖ ≤ e^b). As S_N(A+B) → exp(A+B), uniqueness of limits gives exp(A+B) = exp A exp B. ∎

**(iii)** The identity fails in general. Take A = [[0,1],[0,0]], B = [[0,0],[1,0]]. Then AB = diag(1,0) ≠ diag(0,1) = BA. As A² = B² = 0,
exp A exp B = (I+A)(I+B) = [[2,1],[1,1]], exp B exp A = [[1,1],[1,2]].
With C = A+B = [[0,1],[1,0]], C² = I, so exp(A+B) = [[cosh 1, sinh 1],[sinh 1, cosh 1]]. The three matrices are all different (cosh 1 ≈ 1.543).

*How it fails.* The series may be multiplied out with absolute convergence, so as t → 0
exp(tA)exp(tB) = I + t(A+B) + t²(½A² + AB + ½B²) + O(t³),
exp(t(A+B)) = I + t(A+B) + ½t²(A² + AB + BA + B²) + O(t³),
and
 exp(tA)exp(tB) − exp(t(A+B)) = ½t²(AB − BA) + O(t³).
So if A and B do not commute, exp(tA)exp(tB) ≠ exp(t(A+B)) for all sufficiently small t ≠ 0. Equivalently, the identity holds for all real t if and only if AB = BA. The leading correction is ½[A,B], [A,B] = AB − BA; the Campbell–Hausdorff formula (quoted, not proved) continues it: for small A and B, exp A exp B = exp Z with
Z = A + B + ½[A,B] + (1/12)([A,[A,B]] + [B,[B,A]]) + …, all further terms being iterated commutators.

*At one fixed pair* non-commutation does not force failure. Let K = [[0,−1],[1,0]] and, in 2×2 blocks, A = [[0,0],[0,2πK]], B = [[0,I],[0,2πK]]. As K acts like i (K² = −I, exp(2πK) = exp(4πK) = I), and since for c = 2π, 4π and any block X commuting with K,
exp [[0,X],[0,cK]] = [[I, X(cK)⁻¹(exp(cK) − I)],[0, exp(cK)]] = I,
we have exp A = exp B = exp(A+B) = I, so exp(A+B) = exp A exp B. But AB = [[0,0],[0,−4π²I]] and BA = [[0,2πK],[0,−4π²I]] differ.

## Final results
- (i) converges by the bound ‖A^r/r!‖ ≤ ‖A‖^r/r! and completeness; ‖exp A‖ ≤ e^{‖A‖}.
- (ii) proved.
- (iii) exp(A+B) ≠ exp A exp B in general, with explicit 2×2 example; defect ½t²[A,B] + O(t³) for tA, tB. Commuting is sufficient but, for a single pair, not necessary.

## Check output (IB_analysis-ii_sheet-2_qx87_check.py)
```
exp A exp B = Matrix([[2, 1], [1, 1]])  exp B exp A = Matrix([[1, 1], [1, 2]])  exp(A+B) = Matrix([[cosh(1), sinh(1)], [sinh(1), cosh(1)]])
t^-2 defect minus C/2: [0.005661565770132003, 0.0005654950774684534]
t^-3 defect of exp(t(A+B)+t^2C/2): [0.22676143348557076, 0.22589135727321547, 0.22551260119631722]
|AB-BA| 6.283185307179586 |expA expB-exp(A+B)| 5.4604785983224e-12
ALL OK
```

Confidence: high.
