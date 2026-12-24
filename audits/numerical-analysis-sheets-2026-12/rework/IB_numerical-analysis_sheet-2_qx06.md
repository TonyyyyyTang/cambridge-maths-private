Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/numerical-analysis/sheet-2/qx06

transcription: ok (compared with sheet-2.pdf page 1, question 6, at 150 and 300 dpi; no head-of-sheet conventions apply).

## Part 1: y_{n+1} = p_s(λh) y_n
An s-stage explicit RK method is
k_i = f(t_n + c_i h, y_n + h sum_{j<i} a_{ij} k_j) (i = 1..s),  y_{n+1} = y_n + h sum_i b_i k_i,
with coefficients independent of h, λ, n. Put f(t,y) = λy and z = λh.

Claim: h k_i = q_i(z) y_n with q_i a polynomial, deg q_i <= i, q_i(0) = 0, depending only on the method.
Induction: h k_1 = z y_n, so q_1 = z. If true for j < i, then h k_i = z(y_n + sum_{j<i} a_{ij} q_j(z) y_n), so q_i(z) = z(1 + sum_{j<i} a_{ij} q_j(z)), of degree <= 1 + (i-1) = i and vanishing at 0. (Strict inequality j < i, i.e. explicitness, is what is used.)

Hence y_{n+1} = p_s(z) y_n with p_s = 1 + sum_i b_i q_i in P_s and p_s(0) = 1.

"Of degree s" has to mean "at most s" (p_s in P_s): the coefficient of z^s is b_s a_{s,s-1}...a_{21}, which is non-zero for generic coefficients but may vanish, e.g. s=2, a_21 = 1, b = (1,0) gives 1+z.

## Part 2: no A-stability, no A_0-stability
The linear stability domain is D = {z = λh : y_n -> 0 for every y_0}. A-stable: D contains {Re z < 0}. A_0-stable: D contains the negative real axis. A-stable implies A_0-stable, so it is enough to rule out the second.

y_n = p_s(z)^n y_0, so z in D iff |p_s(z)| < 1.
- p_s not constant: |p_s(x)| -> infinity as x -> -infinity along the reals, so |p_s(x)| > 1 for all sufficiently negative x, and those x are not in D.
- p_s constant: p_s = p_s(0) = 1, y_n = y_0 for all n, D is empty.
In both cases some x < 0 is outside D. So no explicit RK method is A_0-stable, hence none is A-stable.

The constant case needs p_s(0) = 1; a bare polynomial argument would not exclude a constant of modulus < 1.

## Part 3: order s
The method here is explicit (it is false for implicit methods: backward Euler is 1-stage, order 1, with 1/(1-z), not 1+z).
Order s: if y_n = y(t_n) is exact then y(t_{n+1}) - y_{n+1} = O(h^{s+1}) as h -> 0 for every smooth problem. Apply it to y' = y (λ = 1), y(t_n) ≠ 0, y(t_{n+1}) = e^h y(t_n):
e^h - p_s(h) = O(h^{s+1}).
Also e^h = T_s(h) + O(h^{s+1}) with T_s(z) = sum_{m=0}^s z^m/m!. So r = p_s - T_s, a polynomial of degree <= s, satisfies r(h) = O(h^{s+1}) as h -> 0+. If r ≠ 0, let c z^m (m <= s, c ≠ 0) be its lowest non-zero term; r(h)/h^m -> c ≠ 0, while r(h)/h^m = O(h^{s+1-m}) -> 0, a contradiction. So r = 0 and p_s = T_s as polynomials. Because p_s depends only on the method, not on λ or h, p_s(λh) = sum_{m=0}^s (λh)^m/m! for all λ, h.

## Final answers
- p_s = 1 + sum b_i q_i, degree <= s, p_s(0) = 1.
- Never A_0-stable, never A-stable (constant case p_s = 1 included).
- Order s implies p_s(z) = sum_{m=0}^s z^m/m!.

## Check output
```
generic s=1..5: degree s, p(0)=1, leading coeff = b_s*prod a_{i,i-1}
Euler z + 1
midpoint z**2/2 + z + 1
Kutta3 z**3/6 + z**2/2 + z + 1
RK4 z**4/24 + z**3/6 + z**2/2 + z + 1
degree < s and p==1 examples confirmed
backward Euler: 1 + z + z**2 + O(z**3)  vs 1+z
ALL OK
```

## Confidence
Very high.
