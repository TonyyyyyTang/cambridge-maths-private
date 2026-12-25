# Blind rework: IB/markov-chains/sheet-2/qx02

Original page inspected: the transcription is faithful. The sheet does not say that P is irreducible, nor whether a "reversible" P needs an invariant *distribution*.

Convention: P is reversible if there is a probability distribution pi with pi_i p_ij = pi_j p_ji for all i,j (detailed balance, DB). (Then pi is invariant, and the chain started from pi has the same law when time is reversed.) If P is irreducible, pi is the unique invariant distribution, so P is reversible iff its invariant distribution exists and satisfies DB. The generic case is 0<p<1 etc.; degenerate values are treated too.

## Lemma (nearest-neighbour chains)
Let I={0,...,N} or {0,1,2,...} and p_ij=0 for |i-j|>=2. Every invariant distribution (indeed measure) pi satisfies DB.
Proof. Sum pi_j = sum_k pi_k p_kj over j in A={0,...,i} (finite sums, since each column has at most 3 nonzero entries), and write pi_j = sum_k pi_j p_jk on the left. Contributions with both indices in A cancel, leaving flow out = flow in: pi_i p_{i,i+1} = pi_{i+1} p_{i+1,i}. All other DB equations are trivial.

## (a) Reversible, always
DB is the single equation pi_1(1-p)=pi_2 q. For (p,q) != (1,0): pi = (q, 1-p)/(1-p+q). For p=1,q=0, P=I and every pi works. (Irreducible when p<1,q>0.)

## (b) Reversible iff p=1/2
Columns sum to 1, so the uniform distribution is invariant. P is irreducible for every p in [0,1] (for p>0 it contains the cycle 1->2->3->1, for p<1 the cycle 1->3->2->1), so pi=(1/3,1/3,1/3) is the only invariant distribution. DB then says P is symmetric, i.e. p=1-p. So reversible iff p=1/2; otherwise there is a net circulation (Kolmogorov: p^3 versus (1-p)^3 round the cycle).

## (c) Reversible, always
A finite stochastic matrix has an invariant distribution; by the Lemma it satisfies DB. Explicitly, in the irreducible case p_{i,i+1}>0 and p_{i+1,i}>0 for 0<=i<N, and
  pi_i = pi_0 prod_{k=1}^{i} p_{k-1,k}/p_{k,k-1},  pi_0 fixed by sum pi_i = 1 (finite sum).
Without irreducibility DB still has a solution (supported on closed classes), so the conclusion does not need it.

## (d) Reversible iff p<1/2
DB: pi_0 = (1-p)pi_1, p pi_i = (1-p) pi_{i+1} (i>=1). For p<1,
  pi_i = pi_0 p^{i-1}/(1-p)^i, i>=1,
the unique solution up to scale (and, by the Lemma, the only invariant measure). With r=p/(1-p),
  sum_i pi_i = pi_0 [1 + (1/(1-p)) sum_{i>=1} r^{i-1}],
finite iff r<1 iff p<1/2, and then equal to 2 pi_0 (1-p)/(1-2p). So for p<1/2 it is reversible with
  pi_0 = (1-2p)/(2(1-p)),  pi_i = (1-2p)/(2(1-p)^2) (p/(1-p))^{i-1}, i>=1.
(p=0 included: pi=(1/2,1/2,0,...).)
For p>=1/2 there is no invariant distribution (null recurrent at p=1/2, transient for p>1/2), so P is not reversible in the stated sense. For 1/2<=p<1 the infinite *measure* above is still in detailed balance, so with the weaker convention "reversible with respect to some nonzero measure" the answer would be yes for p<1. For p=1 even that fails: DB forces pi=0.

## Final results
(a) reversible for all p,q. (b) reversible iff p=1/2. (c) always reversible. (d) reversible iff p<1/2 (for 1/2<=p<1 only a non-normalisable measure is in detailed balance).

## Check output
```
a Matrix([[q/(-p + q + 1), (1 - p)/(-p + q + 1)]])
b: uniform only; reversible iff p=1/2
c: every invariant vector of 60 random tridiagonal matrices is in detailed balance
d: pi normalised and in detailed balance for p<1/2
ALL PASS
```

## Confidence
High; (d) depends on the convention stated for p >= 1/2.
