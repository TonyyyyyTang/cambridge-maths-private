# IB/numerical-analysis/sheet-1/qx14: blind rework

**Powers of $H$.** Claim: for $k\ge1$
$$H^k=\begin{bmatrix}\alpha^k&\gamma s_k\\0&\beta^k\end{bmatrix},\qquad s_k=\sum_{j=0}^{k-1}\alpha^{j}\beta^{k-1-j}
=\begin{cases}\dfrac{\alpha^k-\beta^k}{\alpha-\beta},&\alpha\ne\beta,\\[2mm] k\alpha^{k-1},&\alpha=\beta.\end{cases}$$
(Empty powers are 1; $H^0=I$.) True for $k=1$ ($s_1=1$). If true for $k$, then $H^{k+1}=H^kH$ has diagonal entries $\alpha^{k+1},\beta^{k+1}$, lower-left entry $0$ and upper-right entry $\gamma\alpha^k+\gamma s_k\beta=\gamma(\alpha^k+\beta s_k)=\gamma s_{k+1}$. The closed forms are the geometric factorisation $(\alpha-\beta)s_k=\alpha^k-\beta^k$ and direct substitution.

**Elements tend to zero.** Let $\rho=\max(|\alpha|,|\beta|)<1$. Then $|\alpha^k|,|\beta^k|\le\rho^k\to0$. Every term of $s_k$ has modulus at most $\rho^{k-1}$, so
$$|(H^k)_{12}|\le|\gamma|\,k\rho^{k-1}\to0,$$
since for $\rho>0$ the ratio of successive values of $k\rho^{k-1}$ is $\frac{k+1}{k}\rho\to\rho<1$ (and for $\rho=0$ it is $0$ for $k\ge2$). This covers $\alpha=\beta$ also, and holds for each fixed $\gamma$, however large.

**Error equation.** $\boldsymbol x^*$ exists and is unique: $\det(I-H)=(1-\alpha)(1-\beta)\ne0$, so $(I-H)\boldsymbol x^*=\boldsymbol b$ has exactly one solution. Subtracting $\boldsymbol x^*=H\boldsymbol x^*+\boldsymbol b$ from $\boldsymbol x^{k+1}=H\boldsymbol x^k+\boldsymbol b$,
$$\boldsymbol x^{k+1}-\boldsymbol x^*=H(\boldsymbol x^k-\boldsymbol x^*),$$
and induction from the trivial case $k=0$ gives $\boldsymbol x^k-\boldsymbol x^*=H^k(\boldsymbol x^0-\boldsymbol x^*)$.

**Convergence.** With $\boldsymbol e=\boldsymbol x^0-\boldsymbol x^*=(e_1,e_2)^T$ fixed,
$$\boldsymbol x^k-\boldsymbol x^*=\begin{bmatrix}\alpha^ke_1+\gamma s_ke_2\\ \beta^ke_2\end{bmatrix}\to\boldsymbol 0,$$
because each element of $H^k$ tends to zero. So $\boldsymbol x^k\to\boldsymbol x^*$ for every $\boldsymbol x^0$. $\square$

Remark (role of large $\gamma$). $\|H\|$ is large, so convergence does not follow from $\|H\|<1$, and the error may first grow: if $e_1=0$, $e_2\neq0$, the first component after one step is $\gamma e_2$. The condition that matters is that the eigenvalues $\alpha,\beta$ have modulus less than 1.

## Final results
- $H^k=\begin{bmatrix}\alpha^k&\gamma(\alpha^k-\beta^k)/(\alpha-\beta)\\0&\beta^k\end{bmatrix}$ if $\alpha\ne\beta$; upper-right entry $k\gamma\alpha^{k-1}$ if $\alpha=\beta$.
- $|(H^k)_{12}|\le|\gamma|k\rho^{k-1}\to0$; $\boldsymbol x^k-\boldsymbol x^*=H^k(\boldsymbol x^0-\boldsymbol x^*)\to\boldsymbol0$.

## Check output
```
PASS: H^k symbolic k<=8 (both cases), error identity, bound, convergence
(alpha,beta,initial error,peak error,error at k=5000):
(0.9, -0.5, 93095.11011158177, 96801.15547303786, 4.513898307157584e-36)
(0.95, 0.95, 288500.5973146564, 280188.579853228, 9.62964972193618e-35)
(0.99, 0.98, 9694255.165469056, 9707591.123062268, 3.0045252457494873e-15)
(0.0, 0.7, 54855.95057453797, 59997.29198328319, 2.256949153578792e-36)
(0.0, 0.0, 15309.2182752443, 4725.65924277774, 0.0)
(-0.9, 0.9, 79139.56345066357, 88153.68264655033, 4.513898307157584e-36)
```
($\gamma=10^4$, 40-digit arithmetic. A first run in double precision failed an absolute tolerance of $10^{-6}$ at $\alpha=.99,\beta=.98$; the higher-precision run passes, so that was rounding on iterates of size about $10^7$ to $10^8$.)

Confidence: high. Statement: the first $b$ is printed non-bold on the sheet as well (page viewed); it is the vector $\boldsymbol b$. The case $\alpha=\beta$ is allowed by the hypotheses and needs its own formula.
