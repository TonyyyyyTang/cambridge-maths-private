# IB_linear-algebra_sheet-4_q09 — blind solution

**Inner product.** Symmetry and bilinearity are clear from the integral. (f,f)=∫f²≥0; if it is 0 then, f² being continuous and ≥0, f=0 on [−1,1], so the polynomial f has infinitely many roots and f=0.

**α is a self-adjoint endomorphism.** If deg f≤n, then (1−t²)f'' and tf' have degree ≤n, so α(f)∈P_n; α is linear. Also α(f)=((1−t²)f')'. Integrating by parts, with 1−t² vanishing at ±1,
 (α(f),g) = [(1−t²)f'g]_{−1}^{1} − ∫(1−t²)f'g' dt = −∫_{−1}^{1}(1−t²)f'g' dt,
which is symmetric in f,g. So (α(f),g)=(α(g),f)=(f,α(g)).

**Eigenvalue.** Let f=ct^k+(lower), c≠0. The coefficient of t^k in α(f) is −k(k−1)c−2kc=−k(k+1)c. So if α(f)=μf, then **μ=−k(k+1)**.

**Exactly one monic eigenvector of each degree.** α(t^j)=−j(j+1)t^j+j(j−1)t^{j−2}, so in the basis 1,t,…,t^n the matrix of α is upper triangular with diagonal entries −j(j+1), 0≤j≤n. These are strictly decreasing in j, so distinct: α has n+1=dim P_n distinct eigenvalues and each eigenspace is one-dimensional. A nonzero vector in the −k(k+1)-eigenspace has some degree d with −d(d+1)=−k(k+1), so d=k. So there is an eigenvector of degree k; and every eigenvector of degree k lies in this one-dimensional space, so exactly one scalar multiple is monic.

**The s_k.** (1−t²)^k has degree 2k and leading term (−1)^kt^{2k}. So s_k has degree exactly k, with leading coefficient (−1)^k(2k)!/k!≠0 (s_0=1).

*Key fact:* if p is a polynomial with deg p<k then (p,s_k)=0. Put w=(1−t²)^k=(1−t)^k(1+t)^k. It has zeros of order k at ±1, so w^{(r)}(±1)=0 for 0≤r≤k−1. Integrating by parts k times, all boundary terms p^{(r)}w^{(k−1−r)}, 0≤r≤k−1, vanish and
 (p,s_k)=(−1)^k∫_{−1}^{1}p^{(k)}(t)(1−t²)^k dt,   (†)
which is 0 as p^{(k)}=0.

**(i)** For i≠j, say i<j (by symmetry): deg s_i=i<j, so (s_i,s_j)=0.

**(ii)** s_0,…,s_n are nonzero and mutually orthogonal, so linearly independent [if Σc_is_i=0, take the inner product with s_j: c_j‖s_j‖²=0]. There are n+1=dim P_n of them, all in P_n, so they are a basis.

**(iii)** Let 1≤k≤n. s_k∈P_k is orthogonal to P_{k−1} by the key fact. The orthogonal complement of P_{k−1} in P_k has dimension (k+1)−k=1, and s_k≠0, so s_k spans it.

**(iv)** s_0=1 and α(1)=0. For k≥1, α maps P_k to P_k and P_{k−1} to P_{k−1} (the first paragraph on α with n replaced by k, k−1). For p∈P_{k−1}, (α(s_k),p)=(s_k,α(p))=0. So α(s_k)∈P_k is orthogonal to P_{k−1}, and by (iii) α(s_k)=μs_k. By the above, μ=−k(k+1).

**Gram–Schmidt.** Applied to 1,x,x²,…, it gives vectors which are the s_k up to nonzero scalars. Reason: Gram–Schmidt gives u_k=x^k−(projection of x^k on span(1,…,x^{k−1})=P_{k−1}), so u_k∈P_k, u_k≠0, u_k⊥P_{k−1}. So u_k lies in the one-dimensional orthogonal complement of P_{k−1} in P_k, which s_k spans (for k=0, both are 1).
Comparing leading coefficients (u_k is monic):
 u_k = (−1)^k (k!/(2k)!) s_k,
which is thus also the unique monic eigenvector of α of degree k.
For the orthonormal version, (†) with p=s_k gives ‖s_k‖²=(2k)!∫(1−t²)^k dt [as (−1)^ks_k^{(k)}=(2k)!]. With ∫_{−1}^{1}(1−t²)^k dt=2^{2k+1}(k!)²/(2k+1)!, ‖s_k‖²=2^{2k+1}(k!)²/(2k+1). So the orthonormal vectors (positive leading coefficient) are
 e_k=(−1)^ks_k/‖s_k‖ = ((−1)^k/(2^k k!))√((2k+1)/2) s_k = √((2k+1)/2) L_k,
where L_k is the Legendre polynomial, s_k=(−1)^k2^kk!L_k.

[The integral: I_k=∫(1−t²)^k satisfies, by parts, I_k=2k∫t²(1−t²)^{k−1}=2k(I_{k−1}−I_k), so I_k=(2k/(2k+1))I_{k−1}, I_0=2, which gives the formula.]

## Final results
- Eigenvalue on degree k: −k(k+1); all distinct, so one monic eigenvector in each degree.
- s_k: orthogonal basis, spans P_k∩P_{k−1}^⊥, α(s_k)=−k(k+1)s_k.
- Gram–Schmidt output is s_k up to scale: monic version (−1)^k k!/(2k)! s_k; orthonormal version (−1)^k s_k/‖s_k‖, ‖s_k‖²=2^{2k+1}(k!)²/(2k+1).

## Check output (SymPy, n=6: self-adjointness, eigenspaces, orthogonality, norms, both Gram–Schmidt scalings)
```
eigenvalues [0, -2, -6, -12, -20, -30, -42]
ALL PASSED for n=6
```
Confidence: high. No problem with the statement.
