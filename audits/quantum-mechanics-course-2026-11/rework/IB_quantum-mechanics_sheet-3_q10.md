Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/quantum-mechanics/sheet-3/q10

Transcription against the print (2025-26 sheet 3, p. 2, Q10): ok.

## Solution

$$S_1S_2=\frac{\hbar^2}4\begin{pmatrix}i&0\\0&-i\end{pmatrix},\quad S_2S_1=\frac{\hbar^2}4\begin{pmatrix}-i&0\\0&i\end{pmatrix}\ \Rightarrow\ [S_1,S_2]=\frac{\hbar^2}{4}\begin{pmatrix}2i&0\\0&-2i\end{pmatrix}=i\hbar S_3 .$$
$$S_2S_3=\frac{\hbar^2}4\begin{pmatrix}0&i\\i&0\end{pmatrix}=-S_3S_2\ \Rightarrow\ [S_2,S_3]=\frac{\hbar^2}4\begin{pmatrix}0&2i\\2i&0\end{pmatrix}=i\hbar S_1 .$$
$$S_3S_1=\frac{\hbar^2}4\begin{pmatrix}0&1\\-1&0\end{pmatrix}=-S_1S_3\ \Rightarrow\ [S_3,S_1]=\frac{\hbar^2}4\begin{pmatrix}0&2\\-2&0\end{pmatrix}=i\hbar S_2 .$$
Since $[S_i,S_j]=-[S_j,S_i]$ and $[S_i,S_i]=0$, all nine cases are $[S_i,S_j]=i\hbar\,\epsilon_{ijk}S_k$.

Each $S_i^2=\frac{\hbar^2}4I$, so
$$S^2=\tfrac34\hbar^2\begin{pmatrix}1&0\\0&1\end{pmatrix}.$$

Every vector is an eigenvector of $S^2$, so the eigenvectors of $S_3$ are simultaneous ones: $\psi_+=\binom10$, $\psi_-=\binom01$ (up to scale), with
$$S_3\psi_\pm=\pm\tfrac12\hbar\,\psi_\pm,\qquad S^2\psi_\pm=\tfrac34\hbar^2\psi_\pm .$$
The first gives $s=\frac12$, and then $s(s+1)=\frac12\cdot\frac32=\frac34$, so the $S^2$ eigenvalue is $\hbar^2s(s+1)$ with the same $s$.

## Final answers
$[S_1,S_2]=i\hbar S_3$, $[S_2,S_3]=i\hbar S_1$, $[S_3,S_1]=i\hbar S_2$ (others by antisymmetry, diagonal ones zero); $S^2=\frac34\hbar^2I$; eigenvectors $(1,0)^T,(0,1)^T$; $S_3=\pm\hbar/2$, $S^2=\frac34\hbar^2$; $s=\frac12$.

## Check output
```
[S_i,S_j]=i hbar eps_ijk S_k; S^2=(3/4)hbar^2 I; s=1/2
PASS q10
```

Confidence: high.

Exposure: none.
