# IB/methods/sheet-3/qx30: independent solution

$(DFT_N\underline a)_k=\sum_{j=0}^{N-1}\omega_N^{jk}a_j$, $k=0,\dots,N-1$, with $\omega_N=e^{-2\pi i/N}$ (the sign convention is irrelevant to the argument; an overall factor $1/\sqrt N$ or $1/N$ can be absorbed in the matrix elements). Matrix elements (powers of $\omega_N$) are taken as given; an "operation" is one addition or multiplication of two complex numbers, and multiplications by 1 are counted.

## (a)
One component is a row times a column: $N$ multiplications $\omega_N^{jk}a_j$, then $N-1$ additions to sum $N$ terms, i.e. $2N-1$. There are $N$ components, so the total is $N(2N-1)=2N^2-N$. $\blacksquare$

## (b)
**Decomposition.** Let $M=N/2$, $b_j=a_{2j}$, $c_j=a_{2j+1}$ ($0\le j<M$). As $\omega_N^2=\omega_M$,
$$(DFT_N\underline a)_k=\sum_{j=0}^{M-1}\omega_N^{2jk}a_{2j}+\sum_{j=0}^{M-1}\omega_N^{(2j+1)k}a_{2j+1}=B_k+\omega_N^k\,C_k,\qquad 0\le k<N,\tag{1}$$
where $B=DFT_M\underline b$, $C=DFT_M\underline c$, with $B_k,C_k$ read periodically mod $M$ (legitimate as $\omega_M^{j(k+M)}=\omega_M^{jk}$). So for $0\le k<M$, using $\omega_N^{M}=-1$,
$$(DFT_N\underline a)_k=B_k+\omega_N^kC_k,\qquad (DFT_N\underline a)_{k+M}=B_k-\omega_N^kC_k.\tag{2}$$

**Count.** Given $B$ and $C$, formula (1) needs one multiplication and one addition for each of $N$ values of $k$: $2N$ operations. So
$$T(N)=2T(N/2)+2N .$$
Put $N=2^m$, $t_m=T(2^m)/2^m$. Then $t_m=t_{m-1}+2$, so $t_m=2m+T(1)$. For $N=1$ the rule of (a) gives $T(1)=2-1=1$ (one multiplication by the $1\times1$ matrix element). Hence
$$\boxed{T(N)=2N\log_2N+N=2^m(2m+1)}$$
Check: $T(2)=6=2\cdot2^2-2$, the direct count for $N=2$; and $T(4)=20<28$.

**Dependence on what is counted.** The recurrence gives, for a cost of $\alpha N$ per level, exactly $T(N)=\alpha N\log_2N+T(1)N$:

| convention | $\alpha$ | $T(1)$ | $T(N)$ |
|---|---|---|---|
| that of part (a), using (1) | 2 | 1 | $2N\log_2N+N$ |
| as above, but $DFT_1$ (the identity) free | 2 | 0 | $2N\log_2N$ |
| using (2), $\omega_N^kC_k$ computed once ($N/2$ mult., $N$ add/subtract), $DFT_1$ free | 3/2 | 0 | $\frac32N\log_2N$ |
| one multiply-and-add per output counted as a single operation, or additions only, $DFT_1$ free | 1 | 0 | $N\log_2N$ |

So the leading term is a constant multiple of $N\log_2N$. **The coefficient is 1, as literally printed, only under the last convention, not under the convention of part (a)**; "leading term $N\log_2N$" has to be read as "of order $N\log_2 N$". I checked the original page: the text is as transcribed, so this is looseness in the source.

**Comparison.** Direct: $2\cdot4^m-2^m$. Fast: $2^m(2m+1)$. The ratio $\dfrac{2\cdot2^m-1}{2m+1}\sim\dfrac{2^m}{m}$ grows exponentially in $m$. (The fast cost is itself exponential in $m$, about $m2^m$; it is the speed-up factor that is exponential.) $\blacksquare$

## Final results
- Direct: $2N^2-N$.
- $(DFT_N a)_k=B_k+\omega_N^kC_k$ with $B,C$ the $DFT_{N/2}$ of even and odd components.
- $T(N)=2T(N/2)+2N$, $T(1)=1$, so $T(N)=2N\log_2N+N$ in the convention of (a); variants in the table.

## Check output (`IB_methods_sheet-3_qx30_check.py`)
```
   N  direct  T=2Nm+N  2Nm  butterfly 3Nm/2
   1       1       1      0      0
   2       6       6      4      3
   4      28      20     16     12
   8     120      56     48     36
  16     496     144    128     96
  32    2016     352    320    240
  64    8128     832    768    576
 128   32640    1920   1792   1344
 256  130816    4352   4096   3072
all outputs agree with direct DFT; all counts as claimed
```

## Confidence
High for the mathematics and for the count in the stated convention; medium on which convention the setter intended, because the printed leading coefficient 1 does not match part (a)'s way of counting.
