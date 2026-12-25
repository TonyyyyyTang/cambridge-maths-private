# Blind rework: IB/linear-algebra/sheet-3/q15

Reading: $A^4=A^2$ and $A^2\ne A$.

**Minimal polynomial.** $A^4=A^2$ iff $m_A\mid x^4-x^2=x^2(x-1)(x+1)$, and $A^2=A$ iff $m_A\mid x(x-1)$. The non-constant monic divisors of $x^2(x-1)(x+1)$ number $3\cdot2\cdot2-1=11$; remove $x,\ x-1,\ x(x-1)$. This leaves eight:
$$x+1,\quad x(x+1),\quad (x-1)(x+1),\quad x(x-1)(x+1),\quad x^2,\quad x^2(x-1),\quad x^2(x+1),\quad x^2(x-1)(x+1).$$
All occur for $5\times5$ matrices: each has degree $\le4$, so take the companion matrix $C(m)$ and add diagonal entries equal to a root of $m$ to reach size 5. (For $x+1$: $A=-I$.)

**Not diagonalisable.** $A$ is diagonalisable iff $m_A$ has no repeated root, so $A$ is non-diagonalisable iff $x^2\mid m_A$, i.e. $m_A$ is one of the last four. (Then $A^2\neq A$ is automatic.) So the eigenvalues lie in $\{0,1,-1\}$, blocks for $\pm1$ have size 1, and blocks for $0$ have size $\le2$ with at least one $J_2=\begin{pmatrix}0&1\\0&0\end{pmatrix}$. Conversely every such matrix satisfies the conditions. So the JNF is
$$J_2^{\oplus k}\oplus(0)^{\oplus z}\oplus(1)^{\oplus p}\oplus(-1)^{\oplus q},\qquad k\ge1,\ 2k+z+p+q=5,$$
with $\chi_A(x)=x^{2k+z}(x-1)^p(x+1)^q$ (convention $\chi_A(x)=\det(xI-A)$; with $\det(A-xI)$ multiply by $-1$).

| $\chi_A$ | JNF(s) up to order of blocks | $m_A$ |
|---|---|---|
| $x^2(x-1)^3$ | $J_2\oplus(1)^3$ | $x^2(x-1)$ |
| $x^2(x-1)^2(x+1)$ | $J_2\oplus(1)^2\oplus(-1)$ | $x^2(x-1)(x+1)$ |
| $x^2(x-1)(x+1)^2$ | $J_2\oplus(1)\oplus(-1)^2$ | $x^2(x-1)(x+1)$ |
| $x^2(x+1)^3$ | $J_2\oplus(-1)^3$ | $x^2(x+1)$ |
| $x^3(x-1)^2$ | $J_2\oplus(0)\oplus(1)^2$ | $x^2(x-1)$ |
| $x^3(x-1)(x+1)$ | $J_2\oplus(0)\oplus(1)\oplus(-1)$ | $x^2(x-1)(x+1)$ |
| $x^3(x+1)^2$ | $J_2\oplus(0)\oplus(-1)^2$ | $x^2(x+1)$ |
| $x^4(x-1)$ | $J_2\oplus(0)^2\oplus(1)$ or $J_2^2\oplus(1)$ | $x^2(x-1)$ |
| $x^4(x+1)$ | $J_2\oplus(0)^2\oplus(-1)$ or $J_2^2\oplus(-1)$ | $x^2(x+1)$ |
| $x^5$ | $J_2\oplus(0)^3$ or $J_2^2\oplus(0)$ | $x^2$ |

Count: $k=1$ gives $z+p+q=3$, $\binom52=10$ forms; $k=2$ gives $z+p+q=1$, 3 forms.

## Final results
- 8 possible minimal polynomials (listed above).
- Non-diagonalisable: 10 characteristic polynomials and 13 JNFs (table).

## Check
All Jordan types of size 5 with eigenvalues in $\{0,\pm1\}$, tested by matrix arithmetic:
```
minimal polynomials: 8
   x + 1 1
   (x - 1)*(x + 1) 4
   x*(x + 1) 4
   x*(x - 1)*(x + 1) 6
   x**2*(x + 1) 4
   x**2*(x - 1)*(x + 1) 3
   x**2*(x - 1) 4
   x**2 2
non-diagonalisable JNFs: 13 char polys: 10
   x**2*(x + 1)**3 [((2,), (), (1, 1, 1))]
   x**2*(x - 1)*(x + 1)**2 [((2,), (1,), (1, 1))]
   x**2*(x - 1)**2*(x + 1) [((2,), (1, 1), (1,))]
   x**2*(x - 1)**3 [((2,), (1, 1, 1), ())]
   x**3*(x + 1)**2 [((2, 1), (), (1, 1))]
   x**3*(x - 1)*(x + 1) [((2, 1), (1,), (1,))]
   x**3*(x - 1)**2 [((2, 1), (1, 1), ())]
   x**4*(x + 1) [((2, 2), (), (1,)), ((2, 1, 1), (), (1,))]
   x**4*(x - 1) [((2, 2), (1,), ()), ((2, 1, 1), (1,), ())]
   x**5 [((2, 2, 1), (), ()), ((2, 1, 1, 1), (), ())]
```
(Triples are block sizes for eigenvalues $0,1,-1$; counts beside minimal polynomials are numbers of JNFs.)

Confidence: high.
