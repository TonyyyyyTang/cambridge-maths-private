# IB_analysis-ii_sheet-2_qx89 — blind solution

Real sequences throughout; e_n is the n-th unit sequence. "Isomorphic" is proved in the strong sense of a linear isometric bijection. For the last part even a linear homeomorphism is ruled out. In each case we use the pairing f_a(x)=Σa_nx_n.

**(i) (ℓ¹)\* ≅ ℓ^∞.** For a∈ℓ^∞, x∈ℓ¹: Σ|a_nx_n|≤‖a‖_∞‖x‖_1. So f_a is well defined, linear, with ‖f_a‖≤‖a‖_∞; a↦f_a is linear. Since |f_a(e_n)|=|a_n| and ‖e_n‖_1=1, ‖f_a‖≥sup|a_n|=‖a‖_∞. So a↦f_a is an isometry, hence injective.
Onto: let f∈(ℓ¹)\*, a_n=f(e_n). Then |a_n|≤‖f‖, so a∈ℓ^∞. For x∈ℓ¹, ‖x−Σ_{n≤N}x_ne_n‖_1=Σ_{n>N}|x_n|→0, so by continuity f(x)=lim Σ_{n≤N}x_na_n=f_a(x). ∎

**(ii) (ℓ²)\* ≅ ℓ².** For a,x∈ℓ², Cauchy–Schwarz gives Σ|a_nx_n|≤‖a‖_2‖x‖_2, so f_a∈(ℓ²)\*, ‖f_a‖≤‖a‖_2. For a≠0, f_a(a/‖a‖_2)=‖a‖_2, so ‖f_a‖=‖a‖_2 (trivial for a=0). Thus a↦f_a is a linear isometry.
Onto: let f∈(ℓ²)\*, a_n=f(e_n), a^{(N)}=Σ_{n≤N}a_ne_n. Then Σ_{n≤N}a_n²=f(a^{(N)})≤‖f‖(Σ_{n≤N}a_n²)^{1/2}, so Σ_{n≤N}a_n²≤‖f‖² for all N and a∈ℓ². For x∈ℓ², Σ_{n≤N}x_ne_n→x in ℓ² (tail of a convergent series), so f(x)=Σa_nx_n=f_a(x). ∎

**c_0 is complete.** Convergent sequences are bounded, so c_0 is a subspace of ℓ^∞. Let (x^{(k)}) be Cauchy in c_0. For each n, |x^{(k)}_n−x^{(l)}_n|≤‖x^{(k)}−x^{(l)}‖_∞, so x^{(k)}_n→x_n for some real x_n. Given ε>0 choose K with ‖x^{(k)}−x^{(l)}‖_∞≤ε for k,l≥K; let l→∞: |x^{(k)}_n−x_n|≤ε for all n and k≥K. Next, x^{(K)}∈c_0, so there is M with |x^{(K)}_n|≤ε for n≥M, whence |x_n|≤2ε for n≥M. So x∈c_0, and ‖x^{(k)}−x‖_∞≤ε for k≥K. So **yes**, c_0 is complete.

**(c_0)\* ≅ ℓ¹.** For a∈ℓ¹, x∈c_0: Σ|a_nx_n|≤‖a‖_1‖x‖_∞, so f_a∈(c_0)\*, ‖f_a‖≤‖a‖_1. Conversely, for any f∈(c_0)\* put a_n=f(e_n) and x^{(N)}=Σ_{n≤N}sgn(a_n)e_n∈c_0, ‖x^{(N)}‖_∞≤1. Then Σ_{n≤N}|a_n|=f(x^{(N)})≤‖f‖ for all N, so a∈ℓ¹ and ‖a‖_1≤‖f‖. For x∈c_0, ‖x−Σ_{n≤N}x_ne_n‖_∞=sup_{n>N}|x_n|→0, so f(x)=Σa_nx_n=f_a(x). So a↦f_a is onto, and, applying the bound to f=f_a, ‖f_a‖=‖a‖_1. It is a linear isometric bijection ℓ¹→(c_0)\*. ∎

**Is (ℓ^∞)\* ≅ ℓ¹? No.** 
The map a↦f_a is still an isometry ℓ¹→(ℓ^∞)\* (upper bound as before; test on (sgn a_n)∈ℓ^∞). It is not onto: on the closed subspace c of convergent sequences L(x)=lim x_n is linear with |L(x)|≤‖x‖_∞; by the Hahn–Banach theorem it extends to some L∈(ℓ^∞)\*. If L=f_a, then a_n=L(e_n)=0 for all n, so L=0, but L(1,1,1,…)=1.

In fact no linear homeomorphism ℓ¹→(ℓ^∞)\* exists at all:
1. ℓ¹ is separable (finitely supported rational sequences are dense). Separability is preserved by homeomorphisms.
2. ℓ^∞ is not separable: the uncountably many 0–1 sequences are at mutual distance 1, so the balls of radius ½ about them are disjoint and every dense set meets each.
3. *If E\* is separable then E is separable.* Let (f_n) be dense in E\*; choose x_n∈E, ‖x_n‖≤1, with |f_n(x_n)|≥½‖f_n‖. Let M be the closed linear span of the x_n; it is separable (rational combinations). If M≠E, Hahn–Banach gives f∈E\*, f≠0, f|_M=0. Then ‖f−f_n‖≥|(f−f_n)(x_n)|=|f_n(x_n)|≥½‖f_n‖, so ‖f‖≤‖f−f_n‖+‖f_n‖≤3‖f−f_n‖ for every n, contradicting density. So M=E.

If (ℓ^∞)\* were isomorphic to ℓ¹ it would be separable by 1, so ℓ^∞ would be separable by 3, contradicting 2. ∎ (The Hahn–Banach theorem is quoted; it is the extra background the question alludes to.)

## Final results
- (ℓ¹)\*≅ℓ^∞, (ℓ²)\*≅ℓ², (c_0)\*≅ℓ¹, all isometrically via a↦(x↦Σa_nx_n).
- c_0 is complete.
- (ℓ^∞)\* is not isomorphic to ℓ¹; it is strictly larger (contains a copy of ℓ¹ and, e.g., extensions of the limit functional).

## Check
Pure proof question; no computation applicable. Confidence: high. No problem with the statement.
