# IB/markov-chains/sheet-1/qx13 (blind solution)

The terms are non-negative, so "the difference" is |F_n-F_{n-1}|.

## Is (F_n) Markov? No.
F_2=1 always, F_3∈{0,2}. Given F_4=1, F_3=0: F_5=1 for certain. Given F_4=1, F_3=2 (path 0,1,1,2,1): F_5∈{1,3} with probability 1/2 each. Both conditions have positive probability, so
P(F_5=3|F_4=1,F_3=0)=0 ≠ 1/2=P(F_5=3|F_4=1,F_3=2). The past matters beyond the present value.
X_n=(F_{n-1},F_n) is Markov: (a,b)→U(a,b)=(b,a+b) or D(a,b)=(b,|a-b|), each with probability 1/2 independently of the past (if the two coincide, probability 1).

## P(reach 3 before returning to 0)
X_1=(0,1)→(1,1) for certain. Let h_{ab} be the probability from (a,b).
- (1,1)→(1,0) [failure] or (1,2): h_11=½h_12.
- (1,2)→(2,3) [success] or (2,1): h_12=½+½h_21.
- (2,1)→(1,3) [success] or (1,1): h_21=½+½h_11.

So h_11=½(½+¼+¼h_11)=3/8+h_11/8, giving **h_11=3/7**.

## Flow diagram
(all arrows have probability 1/2 unless shown)
```
(0,1) -1-> (1,1);  (1,1) -> (1,0) -1-> (0,1)
(1,1) -> (1,2)
(1,2) -> (2,3), (2,1);      (2,1) -> (1,1), (1,3)
(2,3) -> (3,5), (3,1);      (3,1) -> (1,2), (1,4)
(1,3) -> (3,4), (3,2);      (3,2) -> (2,1), (2,5)
```
**General pattern.** For a,b≥0: U(a,b)=(b,a+b), D U(a,b)=(a+b,a), D D U(a,b)=(a,b). (*)
So an up-move from a state w leads to Uw; from Uw one goes up again or down to DUw; from DUw one goes up again or down, back to w. Every up-move is undone by two later down-moves, giving the same picture above every state w.

Precisely: start at w=(1,1) and move to Uw=(1,2). Until w is reached again, the state is V_m...V_1 w, m≥1, with each V_i∈{U,DU}: an up-move adds a new factor U; a down-move changes the last factor U to DU, or deletes the last factor DU, by (*). Give U height 2 and DU height 1, and let H be the total height. Then H goes +2 with an up-move and -1 with a down-move, starts at 2, and H=0 exactly when no factors remain.
While factors remain the state is not (1,1): for positive a,b, U and DU give positive pairs with sum a+2b or 2a+b, greater than a+b, so the sum exceeds 2. Hence from (1,2)

{hit (1,1)} = {H hits 0 from 2}.

## Hitting probability
Let r be the probability that H ever goes down by one level (by translation invariance the same at each level). The walk falls by at most 1 per step, so to hit 0 from 2 it must pass through 1; by the strong Markov property at that first passage, p:=P_{(1,2)}(hit (1,1))=r². Likewise after one up-step three levels must be descended:
r=½+½r³, i.e. (r-1)(r²+r-1)=0, so r=1 or r=(√5-1)/2.
H has i.i.d. steps with mean ½·2-½·1=½>0, so H→∞ a.s. by the strong law; if r=1 then, by the strong Markov property, H would a.s. reach every lower level, a contradiction. So r=(√5-1)/2 and

**p=r²=(3-√5)/2≈0.382.**

(Directly on the diagram: from (1,2), either go to (2,3), whence return to (1,2) has probability p and then p again; or go to (2,1), whence the probability q satisfies q=½+½pq. So p=½p²+½·1/(2-p), i.e. (p-1)(p²-3p+1)=0, with the same root.)

## F_n→∞
**Transience.** From (1,1), with probability ½ the chain returns certainly, via (1,0),(0,1), and with probability ½ it goes to (1,2). The return probability is ½+½p=(5-√5)/4<1, so (1,1) is transient. This alone says that each pair is visited finitely often; for F_n itself we need slightly more, since infinitely many pairs contain a given small number. The inequality p<1 gives it as follows.

**Claim.** For each M there is δ>0 such that from every state of the chain, with probability ≥δ, there is a fixed time k after which F never takes a value ≤M.
Proof. States have non-negative integer entries, not both 0 ((0,0) would need a previous state (0,0)). After k up-moves in a row from (a,b)≠(0,0), the entries are at least consecutive Fibonacci numbers f_{k-1}, f_k; choose k=k(M) with f_{k-1}>M. This has probability at least 2^{-k}; call the state reached w=(c,d), c,d>M. With probability ½ the next move is up, to Uw. By the pattern above, applied over w, the probability that H then never hits 0 is 1-p>0, and while it does not, each state is a product of factors U, DU applied to w. These satisfy min of entries ≥ min(c,d)>M, because U(a,b)=(b,a+b), DU(a,b)=(a+b,a). So take δ=2^{-k-1}(1-p). ∎

Now let T_1 be the first time with F≤M, and T_{j+1} the first time n>T_j+k with F_n≤M. By the strong Markov property at T_j, P(T_{j+1}<∞ | T_j<∞)≤1-δ, so P(T_j<∞ for all j)≤lim(1-δ)^{j-1}=0. Hence a.s. F_n≤M for only finitely many n. Taking M=1,2,3,..., **F_n→∞ almost surely**. ∎

## Final results
- (F_n) is not a Markov chain; (F_{n-1},F_n) is.
- P(3 before returning to 0)=3/7.
- P_{(1,2)}(hit (1,1))=(3-√5)/2.
- F_n→∞ with probability 1.

Statement: "difference" must mean absolute difference (forced by "non-negative"); "F_n→∞" means almost surely.

## Check output
```
P(3 before 0) 0.42857142857142855 0.42857142857142855 left 8.271806125530277e-25
hit within 17 steps: (1,2)->(1,1) 0.3687744140625 (3,5)->(2,3) 0.3687744140625 walk 0.3687744140625
limit 0.3819660112501047 (3-sqrt5)/2 = 0.3819660112501051
smallest F_n, 2500<n<=3000, over 300 runs has 112 digits
OK
```

## Confidence
High. The within-17-steps law of the pair chain agrees exactly with the height walk, whose limit is (3-√5)/2.
