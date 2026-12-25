# IB/markov-chains/sheet-1/qx05 — blind rework

**Unstated assumptions** (original page opened, packet matches it): X₀ must be independent of (Y₁,Y₂,…), and u↦G(i,u) must be (Borel) measurable for each i. The first is essential: with I={0,1}, G(i,u)=1{u<½}, X₀=1{Y₁<½}, we get X₁=X₀, so P(X₁=1|X₀=1)=1, not ½ (while X₂ after X₁ is a fair coin). Both are assumed below.

**Markov property.** Define p_ij = P(G(i,Y₁)=j) = Leb{u∈[0,1]: G(i,u)=j}. Then p_ij≥0 and Σ_j p_ij=1, as the sets {u:G(i,u)=j}, j∈I, partition [0,1]. So P is a stochastic matrix.

By induction X_n is a function of X₀,Y₁,…,Y_n (measurable as I is countable). So the event A={X₀=i₀,…,X_n=i_n} is determined by X₀,Y₁,…,Y_n and is independent of Y_{n+1}. If P(A)>0 and i_n=i,
P(X_{n+1}=j | A) = P(G(i,Y_{n+1})=j, A)/P(A) = P(G(i,Y_{n+1})=j) = p_ij,
using X_n=i on A, then independence, then that Y_{n+1} is uniform. This depends only on i_n=i and j, not on n or i₀,…,i_{n−1}. So (X_n) is a (time-homogeneous) Markov chain with initial distribution that of X₀ and
 **p_ij = P(G(i,Y)=j) = Leb{u∈[0,1] : G(i,u)=j} = ∫₀¹ 1{G(i,u)=j} du.**

**Can all be realized? Yes, in distribution.** Let λ be a distribution and P a stochastic matrix on I. Enumerate I as {1,2,…} (finite or infinite), and set s_{i,0}=0, s_{i,j}=p_i1+…+p_ij. Define
G(i,u)=j if s_{i,j−1} ≤ u < s_{i,j}, and G(i,u)=1 for the remaining u.
For fixed i the intervals are disjoint with union [0,1) (since s_{i,j}→1; the interval is empty when p_ij=0), except possibly u=1, of measure 0. So Leb{G(i,·)=j}=p_ij. Take X₀~λ independent of the Y's (e.g. from another uniform Y₀ and the same construction with λ). By the first part (X_n) is Markov(λ,P), and
P(X₀=i₀,…,X_n=i_n)=λ_{i₀}p_{i₀i₁}…p_{i_{n−1}i_n}, so it has the same law as any given Markov(λ,P) chain.

*Remarks.* (a) For a given chain on its own probability space, the literal identity X_{n+1}=G(X_n,Y_{n+1}) may need extra randomness: a constant chain on a one-point space carries no uniform variable. With independent uniforms V₁,V₂,… independent of the chain, set Y_{n+1}=s_{X_n,X_{n+1}−1}+V_{n+1}p_{X_nX_{n+1}}. Given X₀,…,X_n,V₁,…,V_n, the variable X_{n+1} equals j with probability p_{X_n j} and then Y_{n+1} is uniform on an interval of that length, so Y_{n+1} is uniform on [0,1] whatever the conditioning. Hence the Y's are i.i.d. uniform and independent of X₀, and X_{n+1}=G(X_n,Y_{n+1}) almost surely. (b) A chain with time-dependent transition probabilities needs G_n depending on n.

**Simulation.** Use a (pseudo)random number generator for independent U₀,U₁,… uniform on [0,1).
1. Set X₀ to the least j with λ₁+…+λ_j>U₀.
2. Given X_n=i, draw U_{n+1}; add p_i1,p_i2,… until the sum first exceeds U_{n+1}, at j; set X_{n+1}=j. Repeat.
Since the row sums to 1 and U<1, the search ends after finitely many steps even if I is infinite. If the chain has a natural rule (e.g. a random walk: up if U<p, down otherwise), use this G directly.

## Final results
- p_ij = Leb{u: G(i,u)=j}; proof needs X₀ independent of (Y_n).
- Yes: every (λ,P) is realized in law through G(i,u)=j for s_{i,j−1}≤u<s_{i,j}.
- Simulate by inverse transform with successive uniforms.

## Check
`IB_markov-chains_sheet-1_qx05_check.py`: PASS. Exact interval lengths reproduce a 4×4 rational P; 400000 simulated steps: P(X_{n+1}=j|X_n=i,X_{n−1}=k) within 0.004 of p_ij; rebuilt Y of remark (a): KS 0.0014, lag-1 correlation 0.0007, uniform given X_n; the dependent-X₀ counterexample confirmed.

Confidence: high.
