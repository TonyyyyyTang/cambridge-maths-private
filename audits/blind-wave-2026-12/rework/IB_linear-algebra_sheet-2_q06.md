# IB/linear-algebra/sheet-2/q06 (blind solution)

Convention: $(\operatorname{adj}A)_{ij}=(-1)^{i+j}\det A_{\widehat{ji}}$ (delete row $j$, column $i$). Basic identity, for every $A$:
$$A\operatorname{adj}(A)=\operatorname{adj}(A)A=(\det A)I.\tag{1}$$

## (i)-(iii) for non-singular matrices
If $\det A\ne0$, (1) gives $\operatorname{adj}A=(\det A)A^{-1}$.

(i) $AB$ is non-singular and $\operatorname{adj}(AB)=\det(A)\det(B)B^{-1}A^{-1}=\operatorname{adj}(B)\operatorname{adj}(A)$.

(ii) Taking determinants in (1): $\det A\cdot\det(\operatorname{adj}A)=(\det A)^n$; divide by $\det A$.

(iii) By (ii) $\operatorname{adj}A$ is non-singular, so
$$\operatorname{adj}(\operatorname{adj}A)=\det(\operatorname{adj}A)(\operatorname{adj}A)^{-1}=(\det A)^{n-1}\cdot(\det A)^{-1}A=(\det A)^{n-2}A.$$

## Rank of the adjugate
- $\operatorname{rk}A=n$: $\operatorname{adj}A=(\det A)A^{-1}$ is invertible, rank $n$.
- $\operatorname{rk}A=n-1$: $\det A=0$, so $A\operatorname{adj}A=0$ and $\operatorname{Im}(\operatorname{adj}A)\subseteq\ker A$, which has dimension $1$. So $\operatorname{rk}(\operatorname{adj}A)\le1$. Also $A$ has $n-1$ independent columns; the $n\times(n-1)$ matrix they form has rank $n-1$, so has $n-1$ independent rows, giving a non-zero $(n-1)\times(n-1)$ minor of $A$. Hence $\operatorname{adj}A\ne0$ and its rank is $1$.
- $\operatorname{rk}A\le n-2$: any $n-1$ columns of $A$ are dependent, and remain so after deleting a row, so every $(n-1)$-minor is $0$ and $\operatorname{adj}A=0$.

## Singular $A$: all three still hold
**(i) holds for all $A,B$.** Let $t$ be an indeterminate and work over the field $\mathbb F(t)$. $\det(A+tI)$ and $\det(B+tI)$ are monic polynomials of degree $n$ in $t$, so non-zero in $\mathbb F(t)$. Thus $A+tI$, $B+tI$ are non-singular over $\mathbb F(t)$ and
$$\operatorname{adj}\big((A+tI)(B+tI)\big)=\operatorname{adj}(B+tI)\operatorname{adj}(A+tI).$$
All entries are in $\mathbb F[t]$, so this is an identity of polynomials; evaluating at $t=0$ (a ring homomorphism $\mathbb F[t]\to\mathbb F$, which commutes with forming adjugates) gives $\operatorname{adj}(AB)=\operatorname{adj}(B)\operatorname{adj}(A)$.

(If $\mathbb F$ is infinite this is the hint: for all but finitely many $\lambda\in\mathbb F$ both $A+\lambda I$, $B+\lambda I$ are non-singular, so the polynomial entries agree for infinitely many $\lambda$, hence identically, hence at $\lambda=0$. For finite $\mathbb F$ there may be no good $\lambda$ at all, so one uses $\mathbb F(t)$ or an infinite extension field.)

**(ii) holds.** If $A$ is singular then $\operatorname{rk}(\operatorname{adj}A)\le1<n$, so $\det(\operatorname{adj}A)=0=(\det A)^{n-1}$, as $n-1\ge1$.

**(iii) holds** (with $(\det A)^0=1$ when $n=2$). Let $A$ be singular.
- $n\ge3$: $\operatorname{rk}(\operatorname{adj}A)\le1\le n-2$, so by the rank result applied to $\operatorname{adj}A$, $\operatorname{adj}(\operatorname{adj}A)=0=(\det A)^{n-2}A$.
- $n=2$: $\operatorname{adj}\begin{pmatrix}a&b\\c&d\end{pmatrix}=\begin{pmatrix}d&-b\\-c&a\end{pmatrix}$, and doing this twice returns $A$, for every $A$. So $\operatorname{adj}(\operatorname{adj}A)=A$, which is (iii) with the empty power $0^0$ read as $1$.

## Final results
- (i)-(iii) proved for non-singular $A,B$; rank formula proved over any field.
- (i), (ii), (iii) all remain true for singular $A$ (and $B$), over any field; for $n=2$, (iii) reads $\operatorname{adj}\operatorname{adj}A=A$ with convention $0^0=1$.

## Check output (exhaustive over small finite fields, random by rank for $n=4$)
```
n=2, F_2: all 16 matrices, all 256 pairs OK
n=2, F_3: all 81 matrices, all 6561 pairs OK
n=3, F_2: all 512 matrices, all 262144 pairs OK
n=4, F_10007 random, ranks {0: 85, 1: 70, 2: 84, 3: 85, 4: 76} OK
```
Confidence: high.
