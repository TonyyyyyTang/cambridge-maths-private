Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/numerical-analysis/sheet-3/qx08

## Transcription
transcription: ok. Compared word for word with page 2 (question 8) at 150 dpi. The misprint "Your should find" is in the original and is kept. The sheet head (page 1) states no conventions.

## Solution

**Rotations.** For p<q and a column j, let (α,β) = (m_pj, m_qj). If r = √(α²+β²) > 0 take c = α/r, s = β/r; if r = 0 take c = 1, s = 0. Then Ω^[p,q], equal to I except for the entries (p,p)=(q,q)=c, (p,q)=s, (q,p)=−s, is orthogonal. ΩM differs from M only in rows p and q, which become c·row_p + s·row_q and −s·row_p + c·row_q, and (ΩM)_qj = −sα + cβ = 0. In particular, any column in which rows p and q are both zero stays zero in both rows. (*)

If Ω_N…Ω_1 A = R is upper triangular then A = QR with Q = (Ω_N…Ω_1)^T orthogonal. So we count rotations.

**Part 1.** By definition 0 ≤ k(i) ≤ i−1, and a_ij = 0 for j ≤ k(i). Deal with rows i = 2,3,…,n in turn, and for each i use Ω^[j,i] for j = k(i)+1,…,i−1 in this order, chosen to annihilate the (i,j) entry.

Claim: after row i is dealt with, rows 1..i form an upper trapezoidal block (m_pl = 0 for l<p≤i), and rows i+1..n are still those of A. True for i=1. Suppose true for i−1. Row i is still the original row, so its first k(i) entries vanish. Suppose that just before the rotation with index j, row i vanishes in columns l<j, and rows 1..i−1 are in triangular form. Row j also vanishes in columns l<j. By (*) both rows still vanish there afterwards, so row j keeps its triangular form; and now m_ij = 0 too, so row i vanishes in columns l ≤ j. The other rows do not change. After j = i−1 row i vanishes in columns 1..i−1. (If k(i)=i−1, nothing is needed.) The claim follows by induction; i=n gives R.

Row i costs i−1−k(i) rotations, and k(1)=0, so the total is Σ_{i=1}^n (i−1−k(i)) = n(n−1)/2 − Σk(i). It is "at most" since a rotation may be omitted if its target is already zero.

**Part 2.** Let n ≥ 2 (for n=1 no rotation is needed, and 2n−3 is meaningless). Applied to A directly, part 1 gives nothing: k(i)=0 for all i if the first column has no zeros. First annihilate the first-column entries from the bottom upwards, each against the row directly above: Ω^[i−1,i] for i = n, n−1, …, 3, chosen to annihilate the (i,1) entry. These are n−2 rotations.

Claim: just after the rotation with index i, rows i,…,n vanish in columns l ≤ row index −2, and rows 1..i−1 vanish in columns 2 ≤ l < row index. Before the rotation with index i, row i−1 is original, since earlier rotations used only rows ≥ i: nonzero only in columns 1 and ≥ i−1. Row i has been touched at most by the rotation [i,i+1], as its upper row. It was originally nonzero only in columns 1 and ≥ i, and row i+1 at that time only in columns 1 and ≥ i+1, so row i is still nonzero only in columns 1 and ≥ i. Now rotate rows i−1, i: both vanish in columns 2..i−2, so still do; the (i,1) entry becomes 0. So new row i is nonzero only in columns ≥ i−1, and new row i−1 only in columns 1 and ≥ i−1. Row i is not touched again. This closes the induction (downwards on i).

After i=3: rows i = 3..n vanish in columns 1..i−2, i.e. the matrix H is upper Hessenberg. (Row 2 has no restriction.) So for H, k(i) ≥ i−2 for i ≥ 2, k(1)=0, and part 1 needs at most Σ_{i=2}^n (i−1−(i−2)) = n−1 rotations, namely Ω^[1,2], Ω^[2,3], …, Ω^[n−1,n]. The total is (n−2)+(n−1) = 2n−3. If H = Q_1^T A and H = Q_2 R then A = (Q_1Q_2)R, a QR factorization of A.

The choice of rotations matters: if the first-column entries were all annihilated against row 2, the rows 3..n would fill in from column 2 on, leaving k(i)=1 only.

## Final answers
- Count for general A: Σ_i (i−1−k(i)) = n(n−1)/2 − Σk(i), working row by row, left to right, against rows j = k(i)+1,…,i−1.
- Arrow matrix: Ω^[n−1,n], Ω^[n−2,n−1], …, Ω^[2,3] (n−2 rotations, on column 1) give upper Hessenberg form, then n−1 more; total 2n−3 (n ≥ 2).

## Check output (IB_numerical-analysis_sheet-3_qx08_check.py)
```
part 1: all 873 leading-zero patterns with n<=6 pass
part 2: arrow matrices n=2..14 pass, count 2n-3 for generic entries
n=5, eliminating against row 2 instead: k = [0, 0, 1, 1, 1] needs 7 more (vs 4)
```
The checks are in floating point, with the annihilated entry set to zero.

## Confidence
High (both parts proved; counts confirmed by computation).
