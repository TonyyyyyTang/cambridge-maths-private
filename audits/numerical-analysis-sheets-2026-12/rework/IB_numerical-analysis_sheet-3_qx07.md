Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/numerical-analysis/sheet-3/qx07

transcription: ok (compared word for word with page 2; the matrix of Exercise 6 also agrees with the printed page).

A = [[6,6,1],[3,6,1],[2,1,1]], det A = 15.

## Factorization, order (1,2),(1,3),(2,3)
1. Omega^(1,2), c = 2/sqrt5, s = 1/sqrt5 (from (6,3), length 3 sqrt5):
   rows become (15,18,3)/sqrt5, (0,6,1)/sqrt5, (2,1,1).
2. Omega^(1,3), c = 3 sqrt5/7, s = 2/7 (from (3 sqrt5, 2), length 7):
   rows become (7,8,11/7), (0,6,1)/sqrt5, (0,-3,9/7)/sqrt5.
3. Omega^(2,3), c = 2/sqrt5, s = -1/sqrt5 (from (6,-3)/sqrt5, length 3):
   rows become (7,8,11/7), (0,3,1/7), (0,0,5/7).
So R = [[7,8,11/7],[0,3,1/7],[0,0,5/7]] and
Q = (Omega^(2,3) Omega^(1,3) Omega^(1,2))^T = (1/7)[[6,-2,-3],[3,6,2],[2,-3,6]]. QR = A checked.

## Why any initial type is possible
Three subdiagonal zeros are needed. Omega^(p,q) changes only rows p and q; for a pair (x,y) of entries in one column it can be chosen to make either member zero (c = x/h, s = y/h, h = sqrt(x^2+y^2); identity if h = 0). Once two rows both have 0 in column 1, rotating them together keeps those zeros.
- Start (1,2): kill a21; then (1,3) kills a31 without touching row 2; then (2,3) kills entry (3,2), column 1 zeros of rows 2,3 kept.
- Start (1,3): kill a31; then (1,2) kills a21 without touching row 3; then (2,3).
- Start (2,3): kill a31 against a21 (or a21 against a31); then (1,2) (or (1,3)) kills the remaining entry of column 1, without touching the row that already has its zero; then (2,3).
In each case three rotations give an upper triangular R. All orders carried out exactly below; same R and Q.

## Independence of the initial choice
A = QR with Q orthogonal. A is nonsingular (det 15), so R is nonsingular, so every r_ii is nonzero, r_ii is the leading nonzero element of row i, and the condition says r_ii > 0.
Let A = QR = Q'R' be two results. S = Q'^T Q = R' R^{-1} is orthogonal and upper triangular (inverse of an upper triangular matrix, and products of such, are upper triangular), with diagonal r'_ii/r_ii > 0. S^{-1} is upper triangular and equals S^T, which is lower triangular, so S is diagonal; S^T S = I gives diagonal entries +-1, positive, so S = I. Hence Q = Q', R = R'.

The condition can be met with three rotations for each start: choose the signs of the rotations so that r11 > 0 (last rotation involving row 1) and r22 > 0 (last (2,3) rotation). Rotations have determinant 1, so r11 r22 r33 = det A = 15 > 0 and r33 > 0 automatically.
Nonsingularity matters: [[0,1],[0,0]] = I [[0,1],[0,0]] = [[0,1],[-1,0]] [[0,0],[0,1]] are two factorizations with positive leading entries. The question is about the nonsingular matrix of Exercise 6, so no gap.

## Final answers
Q = (1/7)[[6,-2,-3],[3,6,2],[2,-3,6]], R = [[7,8,11/7],[0,3,1/7],[0,0,5/7]].

## Check output
```
order (1,2),(1,3),(2,3)
    [[3*sqrt(5), 18*sqrt(5)/5, 3*sqrt(5)/5], [0, 6*sqrt(5)/5, sqrt(5)/5], [2, 1, 1]]
    [[7, 8, 11/7], [0, 6*sqrt(5)/5, sqrt(5)/5], [0, -3*sqrt(5)/5, 9*sqrt(5)/35]]
    [[7, 8, 11/7], [0, 3, 1/7], [0, 0, 5/7]]
    R and Q as claimed
order (1,3),(1,2),(2,3)
    [[2*sqrt(10), 19*sqrt(10)/10, 2*sqrt(10)/5], [3, 6, 1], [0, -3*sqrt(10)/10, sqrt(10)/5]]
    [[7, 8, 11/7], [0, 9*sqrt(10)/10, 4*sqrt(10)/35], [0, -3*sqrt(10)/10, sqrt(10)/5]]
    [[7, 8, 11/7], [0, 3, 1/7], [0, 0, 5/7]]
    R and Q as claimed
order (2,3),(1,2),(2,3)
    [[6, 6, 1], [sqrt(13), 20*sqrt(13)/13, 5*sqrt(13)/13], [0, -9*sqrt(13)/13, sqrt(13)/13]]
    [[7, 8, 11/7], [0, 6*sqrt(13)/13, 17*sqrt(13)/91], [0, -9*sqrt(13)/13, sqrt(13)/13]]
    [[7, 8, 11/7], [0, 3, 1/7], [0, 0, 5/7]]
    R and Q as claimed
order (2,3),(1,3),(2,3)
    [[6, 6, 1], [0, 9*sqrt(13)/13, -sqrt(13)/13], [sqrt(13), 20*sqrt(13)/13, 5*sqrt(13)/13]]
    [[7, 8, 11/7], [0, 9*sqrt(13)/13, -sqrt(13)/13], [0, 6*sqrt(13)/13, 17*sqrt(13)/91]]
    [[7, 8, 11/7], [0, 3, 1/7], [0, 0, 5/7]]
    R and Q as claimed
singular example: [[0,1],[0,0]] = I*[[0,1],[0,0]] = [[0,1],[-1,0]]*[[0,0],[0,1]]
```

Confidence: very high.
