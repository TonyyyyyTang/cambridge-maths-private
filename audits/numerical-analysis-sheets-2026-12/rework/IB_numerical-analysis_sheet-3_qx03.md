Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/numerical-analysis/sheet-3/qx03

transcription: ok (compared word for word with page 1 of the archived sheet; the sheet head carries no conventions).

## Solution

Notation: l_i is column i of L, u_ij, l_ij are entries, L_k and U_k are the leading k x k blocks, L^(k) is the n x k matrix of the first k columns of L.

**(a) Rows.** For i <= k, l_ij = 0 when j > i, in particular when j > k. So
row_i(A) = sum_{j<=k} l_ij row_j(U), i.e. [first k rows of A] = L_k [first k rows of U].
Hence each of the first k rows of A is in the span of the first k rows of U. L_k is lower triangular with unit diagonal, so det L_k = 1 and L_k is invertible; multiplying by L_k^{-1} gives the first k rows of U as combinations of the first k rows of A. The two spans are equal. (U may be singular; nothing about dimension is claimed.)

**(b) Columns.** For j <= k, u_ij = 0 when i > j, so
column_j(A) = sum_{i<=j} u_ij l_i, in span{l_1,...,l_k}. In matrix form B_k = L^(k) U_k.
The span has dimension exactly k: the top k rows of L^(k) form L_k, which is invertible, so L^(k) c = 0 implies L_k c = 0 implies c = 0.

**(c) Deduction.** Suppose A = LU of the given form exists.
- By (a), restrict the k rows to their first k components (a linear map, so it preserves equality of spans): the rows of H_k and of U_k span the same space, so rank H_k = rank U_k (H_k = L_k U_k).
- By (b), B_k = L^(k) U_k, and L^(k) is injective (independent columns), so B_k x = 0 iff U_k x = 0; rank-nullity gives rank B_k = rank U_k.
So rank H_k = rank B_k for every k. Contrapositive: if rank H_k < rank B_k for some k, no such factorization exists. (Always rank H_k <= rank B_k, since the rows of H_k are rows of B_k; for k = n they are the same matrix.)

## Final answers
All three statements proved; in fact existence forces rank H_k = rank B_k for all k.

## Check output
```
random singular/nonsingular LU products: all 600 (matrix, k) cases ok
2x2 over {-1,0,1}: 18 of 81 have rank H_1 < rank B_1, none has an LU factorization
```

Confidence: very high.
