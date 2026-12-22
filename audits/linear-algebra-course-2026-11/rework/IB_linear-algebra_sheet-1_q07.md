Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-1/q07

Transcription against the archived page 2: ok.

## Solution

Write $b_1=(1,1,1)^T$, $b_2=(1,1,0)^T$, $b_3=(1,0,0)^T$. These form a basis, since the matrix with these columns has determinant $-1$. Then
\[
\alpha(b_1)=\begin{pmatrix}3\\3\\2\end{pmatrix}=2b_1+b_2,\qquad
\alpha(b_2)=\begin{pmatrix}3\\2\\0\end{pmatrix}=2b_2+b_3,\qquad
\alpha(b_3)=\begin{pmatrix}2\\0\\0\end{pmatrix}=2b_3 .
\]
The columns of the required matrix are the coordinates of these images, so it is
\[
\begin{pmatrix}2&0&0\\1&2&0\\0&1&2\end{pmatrix}.
\]

**Identity matrix.** The matrix of $\alpha$ is the identity with respect to bases $(v_i)$ of the domain and $(w_i)$ of the range iff $w_i=\alpha(v_i)$ for each $i$. The given matrix has determinant $8\ne0$, so $\alpha$ is an isomorphism and carries any basis to a basis. Take the standard basis for the domain and its image, the columns of the given matrix, for the range:
\[
\text{domain: }\begin{pmatrix}1\\0\\0\end{pmatrix},\begin{pmatrix}0\\1\\0\end{pmatrix},\begin{pmatrix}0\\0\\1\end{pmatrix};\qquad
\text{range: }\begin{pmatrix}2\\0\\0\end{pmatrix},\begin{pmatrix}1\\2\\0\end{pmatrix},\begin{pmatrix}0\\1\\2\end{pmatrix}.
\]

## Final answers

- Matrix $\begin{pmatrix}2&0&0\\1&2&0\\0&1&2\end{pmatrix}$ (images as columns).
- Domain $e_1,e_2,e_3$; range $(2,0,0)^T,(1,2,0)^T,(0,1,2)^T$. Not unique: any basis $(v_i)$ with $(\alpha(v_i))$ is correct.

## Check output

```
PASS matrix [[2,0,0],[1,2,0],[0,1,2]]; standard/image bases give the identity
```

Confidence: high. Exposure: none.
