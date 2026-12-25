# IB_markov-chains_sheet-2_q06 — blind solution

**Assumption.** Exercise 1.12 is not reproduced on the sheet (original page inspected; the transcription agrees with it). I take it to be the standard exercise: the chain on {0,1,2,…} with p_{01}=1 and, for i≥1, p_{i,i+1}+p_{i,i−1}=1, p_{i,i+1}=((i+1)/i)²p_{i,i−1}, where one shows P_0(X_n≥1 for all n≥1)=6/π². The second chain is the same with exponent α. The results below hold for any initial distribution.

## Number of visits
Let V_i=Σ_{n≥0}1{X_n=i}, f_i=P_i(return to i). By the strong Markov property at successive visits, P_i(V_i≥r+1)=f_i^r.
- **(a) Transient** (f_i<1): from i, V_i is geometric, P_i(V_i=r)=f_i^{r−1}(1−f_i), r≥1, with finite mean 1/(1−f_i)=Σ_np_ii(n). From any initial state j, conditioning on the first hit of i, E_j V_i=P_j(hit i)/(1−f_i)<∞. So for a transient chain each state is visited only finitely often, a.s., from any start.
- **(b) Recurrent** (f_i=1): P_i(V_i=∞)=1: started at i, the chain visits i infinitely often a.s. (and E_iV_i=∞). From j, P_j(V_i=∞)=P_j(hit i). If the chain is irreducible and recurrent then P_j(hit i)=1 for all i,j, so a.s. every state is visited infinitely often. [Proof: i leads to j, so with positive probability from i the chain visits j before returning to i; if P_j(hit i)<1 then with positive probability it would never return to i, contradicting recurrence.]

## Transience/recurrence for general α>0
The chain is irreducible, since 0→1 and p_{i,i±1}>0 for i≥1. Let h_i=P_i(hit 0), the minimal non-negative solution of h_0=1, h_i=p_{i,i+1}h_{i+1}+p_{i,i−1}h_{i−1} (i≥1). With u_i=h_{i−1}−h_i (i≥1) this reads p_{i,i+1}u_{i+1}=p_{i,i−1}u_i, i.e. u_{i+1}=(i/(i+1))^α u_i, so
 u_i=u_1 i^{−α},  h_i=1−u_1Σ_{j=1}^{i}j^{−α}.

- **α≤1:** Σj^{−α}=∞. Since 0≤h_i≤1 for all i, u_1=0 and h_i=1 for all i. Then P_0(return to 0)=h_1=1: recurrent.
- **α>1:** ζ(α)=Σj^{−α}<∞. Non-negativity for all i holds iff u_1≤1/ζ(α); the minimal solution has u_1=1/ζ(α). So P_0(return to 0)=h_1=1−1/ζ(α)<1: transient, with escape probability 1/ζ(α).

## The chain of Exercise 1.12 (α=2)
P_0(never return to 0)=1/ζ(2)=6/π²>0, so 0 is transient and, by irreducibility, every state is transient. By definition of divergence, {X_n→∞}={∀m ∃n: X_N≥m for all N≥n}; this gives the first equality. Fix m. By (a), each of the finitely many states 0,…,m−1 is a.s. visited only finitely often, so a.s. there is a last time any of them is visited, and after it X_N≥m. So the event A_m={∃n: X_N≥m ∀N≥n} has probability 1. The intersection over countably many m also has probability 1: P(X_n→∞)=1. ∎

## General α
- **α>1:** transient, so the same argument gives P(X_n→∞)=1.
- **0<α≤1:** irreducible and recurrent, so a.s. X_n=0 for infinitely many n, and X_n does not tend to ∞: P(X_n→∞)=0.

## Final results
- Transient: finitely many visits to each state a.s. (geometric from the state itself, finite mean). Recurrent: infinitely many visits a.s. starting from the state; in an irreducible recurrent chain, to every state from every start.
- α=2: P(X_n→∞)=1.
- P(X_n→∞)=0 for 0<α≤1, and 1 for α>1.

## Check output (numerical elimination for the hitting probabilities, and simulation)
```
1.5 escape prob 0.38308667002487795 1/zeta 0.38279338399943236
2 escape prob 0.607927471429245 1/zeta 0.6079271018540267
3 escape prob 0.8319073725810535 1/zeta 0.8319073725807075
6/pi^2 = 0.6079271018540267
0.3 P_1(M before 0), M=1e2,1e4,1e6: [0.028485918608092797, 0.0011105008003452488, 4.416875717794255e-05]
0.5 P_1(M before 0), M=1e2,1e4,1e6: [0.05379350788889603, 0.005036650561687672, 0.0005003651839942114]
1 P_1(M before 0), M=1e2,1e4,1e6: [0.19277563597396064, 0.10217002976192235, 0.06947953763854542]
0.5 mean visits to 0: 24.083333333333332 mean final X: 144.76666666666668
2 mean visits to 0: 0.38333333333333336 mean final X: 204.36666666666667
ALL PASSED
```
(Elimination truncates at M=10^6, hence the small gap for α=1.5; mean returns to 0 for α=2 should be π²/6−1≈0.645, consistent with 60 runs.)

Confidence: high, given the identification of Exercise 1.12.
