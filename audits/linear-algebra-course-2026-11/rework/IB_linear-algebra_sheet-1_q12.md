Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-1/q12

Transcription: ok (compared with page 2 of the archived PDF).

## Solution
**Linearity.** $\beta\circ\theta\circ\alpha$ is a composite of linear maps $T\to U\to V\to W$, so $\Phi$ does take values in $\mathcal L(T,W)$. For $\theta_1,\theta_2\in\mathcal L(U,V)$, $\lambda,\mu\in\mathbb F$ and $t\in T$,
$$\Phi(\lambda\theta_1+\mu\theta_2)(t)=\beta\big(\lambda\theta_1(\alpha t)+\mu\theta_2(\alpha t)\big)=\lambda\beta\theta_1\alpha(t)+\mu\beta\theta_2\alpha(t),$$
using the pointwise definition of the operations and the linearity of $\beta$. So $\Phi(\lambda\theta_1+\mu\theta_2)=\lambda\Phi(\theta_1)+\mu\Phi(\theta_2)$. No finiteness is needed.

**Rank.** Let the spaces be finite-dimensional. Choose bases of $T$ and $U$ in which $\alpha$ has matrix $\begin{pmatrix}I_r&0\\0&0\end{pmatrix}$, and bases of $V$ and $W$ in which $\beta$ has matrix $\begin{pmatrix}I_s&0\\0&0\end{pmatrix}$. This is possible since the ranks are $r$ and $s$, and the two choices are independent, as they concern different pairs of spaces (if some of the spaces coincide we may still use different bases for each role).

Let $\theta$ have matrix $C$ ($\dim V\times\dim U$) in the chosen bases, written in blocks with $C_{11}$ of size $s\times r$. Then $\Phi(\theta)$ has matrix
$$\begin{pmatrix}I_s&0\\0&0\end{pmatrix}\begin{pmatrix}C_{11}&C_{12}\\C_{21}&C_{22}\end{pmatrix}\begin{pmatrix}I_r&0\\0&0\end{pmatrix}=\begin{pmatrix}C_{11}&0\\0&0\end{pmatrix}.$$
Every matrix $C$ represents some $\theta$, so $C_{11}$ runs over all $s\times r$ matrices. Since taking matrices is a linear isomorphism, $\operatorname{Im}\Phi$ is isomorphic to the space of $s\times r$ matrices, and
$$\operatorname{rank}\Phi=rs.$$
If $r=0$ or $s=0$ then $\Phi=0$ and the formula still holds. $\square$

(Equivalently: $\operatorname{Im}\Phi=\{\psi\in\mathcal L(T,W):\ker\alpha\le\ker\psi,\ \operatorname{Im}\psi\le\operatorname{Im}\beta\}\cong\mathcal L(T/\ker\alpha,\operatorname{Im}\beta)$, of dimension $rs$; and the nullity is $\dim U\dim V-rs$.)

## Final answer
$\Phi$ is linear and $\operatorname{rank}\Phi=rs$.

## Check output (IB_linear-algebra_sheet-1_q12_check.py)
```
46 cases, including r=0 and s=0
PASS: rank(Phi) = r*s in all cases
```

## Confidence
High.

## Exposure
none
