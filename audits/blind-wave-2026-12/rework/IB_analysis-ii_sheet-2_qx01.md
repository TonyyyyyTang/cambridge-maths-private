# IB/analysis-ii/sheet-2/qx01 — blind rework

Convention: sup_I f, inf_I f only make sense for I ⊂ [a,b], so in the definition of E_j the intervals I are taken inside [a,b] (or one reads sup/inf over I∩[a,b]; for y ∈ (a,b) this gives the same set, since I∩(a,b) is an open interval containing y with no larger oscillation). Write osc_I f = sup_I f − inf_I f = sup_{x,x'∈I}|f(x)−f(x')|, and M = sup|f| < ∞. Partition cells are indexed k = 0,…,n−1.

## (a)
Let y ∈ (a,b).

*f continuous at y ⇒ no such ε.* Given ε>0 choose δ>0 with (y−δ,y+δ) ⊂ (a,b) and |f(x)−f(y)| < ε/2 there. On I=(y−δ,y+δ), |f(x)−f(x')| < ε, so osc_I f ≤ ε. So the condition fails for every ε.

*No such ε ⇒ f continuous at y.* Given ε>0 there is an open I ⊂ [a,b], y∈I, with osc_I f ≤ ε. I contains some (y−δ,y+δ), on which |f(x)−f(y)| ≤ ε. As ε was arbitrary, f is continuous at y.

This is the stated equivalence. If y ∈ D_f∩(a,b), choose j with 1/j ≤ ε_y; then osc_I f > ε_y ≥ 1/j for all I∋y, so y∈E_j. Conversely y∈E_j satisfies the condition with ε=1/j, so y∈D_f. Hence D_f∩(a,b)=∪_j E_j.

## (b)
*Why E_j suffices.* D_f ⊂ {a}∪{b}∪∪_j E_j, and a countable union of null sets is null: given η>0 cover the m-th set by countably many open intervals of total length < η2^{−m}; all of them together form a countable family of total length < η. Single points are null.

*The estimate.* Let k∈K and y∈E_j∩(a_k,a_{k+1}). The open interval (a_k,a_{k+1}) ⊂ [a,b] contains y, so
sup_{[a_k,a_{k+1}]}f − inf_{[a_k,a_{k+1}]}f ≥ osc_{(a_k,a_{k+1})} f > 1/j.
All terms of U−L are ≥ 0, so
(1/j) Σ_K (a_{k+1}−a_k) ≤ Σ_K (sup−inf)(a_{k+1}−a_k) ≤ U(P,f)−L(P,f) < ε/j,
so Σ_K(a_{k+1}−a_k) < ε (trivially if K=∅).

*Deduction.* Put σ = ε − Σ_K(a_{k+1}−a_k) > 0. The finitely many intervals (a_k,a_{k+1}), k∈K, cover E_j except possibly for points among a_0,…,a_n. Cover each a_i by an open interval of length σ/(2(n+1)). Total length ≤ ε − σ + σ/2 < ε. (A finite family can be padded to a sequence by empty intervals, or by intervals of total length < σ/4.) Such P exists for each ε by integrability (Riemann's criterion), so E_j is null, and hence D_f is null.

## (c)
Suppose (c,d) ⊂ ∪I_j, c<c̃<d̃<d.

*Finite subcover.* If no N works, for each N pick x_N∈[c̃,d̃] \ ∪_{j≤N}I_j. By Bolzano–Weierstrass x_{N_l}→x for a subsequence, and x∈[c̃,d̃]⊂(c,d) as [c̃,d̃] is closed. So x∈I_m for some m; I_m is open, so x_{N_l}∈I_m for all large l. Taking also N_l ≥ m contradicts the choice of x_{N_l}.

*Finite covers.* Claim: if p ≤ q and [p,q] ⊂ ∪_{j=1}^N I_j then q−p ≤ Σ_{j≤N}|I_j|. Induction on N. N=1: I_1=(α,β) contains p and q, so q−p<β−α. For N>1, relabel so that q∈I_N=(α,β). If α<p then q−p<β−α=|I_N|. If α≥p, then [p,α] is disjoint from I_N, so [p,α]⊂∪_{j<N}I_j and α−p ≤ Σ_{j<N}|I_j| by induction; also q−α<β−α=|I_N|. Add.

So d̃−c̃ ≤ Σ_{j≤N}|I_j| ≤ Σ_{j=1}^∞|I_j|, the right side not depending on c̃,d̃. Let c̃↓c, d̃↑d: d−c ≤ Σ|I_j|.
(Empty intervals I_j may be allowed, with length 0; they can be discarded.)

## (d)
*Existence of δ.* F=[a,b]\∪I_j is closed and bounded, and f (as a function on [a,b]) is continuous at each point of F since D_f⊂∪I_j. If no δ works, for each n there are x_n∈F, y_n∈[a,b], |x_n−y_n|<1/n, |f(x_n)−f(y_n)|≥ε. By Bolzano–Weierstrass x_{n_l}→x, x∈F as F is closed, and y_{n_l}→x too. By continuity at x, f(x_{n_l})−f(y_{n_l})→f(x)−f(x)=0, a contradiction. (If F=∅ any δ works.)

*Cells with k∈K.* Pick x∈F∩[a_k,a_{k+1}]. Every y in the cell has |x−y|≤a_{k+1}−a_k<δ, so f(x)−ε<f(y)<f(x)+ε. Hence sup−inf ≤ 2ε on the cell.

*Cells with k∉K.* [a_k,a_{k+1}]∩F=∅ and the cell lies in [a,b], so [a_k,a_{k+1}]⊂∪_jI_j; thus (a_k,a_{k+1}) ⊂ ∪_j (I_j∩(a_k,a_{k+1})), where each I_j∩(a_k,a_{k+1}) is an open interval or empty. By (c), a_{k+1}−a_k ≤ Σ_j |I_j∩(a_k,a_{k+1})|. For fixed j the intervals I_j∩(a_k,a_{k+1}) are pairwise disjoint subintervals of I_j, finitely many, so their lengths sum to at most |I_j|. Therefore (non-negative terms)
Σ_{k∉K}(a_{k+1}−a_k) ≤ Σ_j Σ_{k∉K}|I_j∩(a_k,a_{k+1})| ≤ Σ_j|I_j| < ε.

*Conclusion.* On any cell sup−inf ≤ 2M. So
U−L ≤ 2ε Σ_K(a_{k+1}−a_k) + 2M Σ_{k∉K}(a_{k+1}−a_k) ≤ 2ε(b−a) + 2M Σ_{k∉K}(a_{k+1}−a_k).
If M>0 the last term is < 2Mε, giving U−L<2(b−a+M)ε. If M=0 then f≡0 and U−L=0<2(b−a)ε. So the strict bound always holds. Partitions of mesh <δ exist and ε>0 was arbitrary, M and b−a being fixed, so Riemann's criterion shows f is integrable. ∎

## Final results
- (a) equivalence and D_f∩(a,b)=∪E_j proved; (b) Σ_K<ε, D_f null; (c) d−c≤Σ|I_j|; (d) δ exists, U−L<2(b−a+sup|f|)ε, f integrable.

## Statement remarks
In E_j the condition I⊂[a,b] is left out; harmless with the convention above. No misprint.

## Check
`_check.py`: exact rational tests of the finite-cover inequality (3000 random covers) and of the bounds in (b), (d) for truncated Thomae functions; ALL OK. Supplements the proof only.

Confidence: high.
