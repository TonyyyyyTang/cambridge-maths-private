Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx63

Transcription compared with 2012-13 sheet-2.pdf page 1, question 10: ok.

## (a)

By the chain rule $x\mapsto\sin mx$ is differentiable on $\mathbb R$ with derivative $m\cos mx$. A finite linear combination of differentiable functions is differentiable with the corresponding derivative (sum and scalar multiple rules, by induction on $n$), so $\sum_{m=1}^n a_m\sin mx$ is differentiable on $\mathbb R$ with derivative $\sum_{m=1}^n ma_m\cos mx$. Restricting to $[-\pi,\pi]$, $f_n$ is differentiable there (one-sided at $\pm\pi$) with
$$f_n'(x)=\sum_{m=1}^n ma_m\cos mx .$$

## (b) Continuity of $f$

For all $x\in[-\pi,\pi]$, $|a_m\sin mx|\le|a_m|$ and $\sum|a_m|<\infty$. So $\sum a_m\sin mx$ converges absolutely for each $x$, $f$ is well defined, and
$$|f(x)-f_n(x)|\le\sum_{m>n}|a_m|\to0,$$
with a bound independent of $x$. Hence $f_n\to f$ uniformly on $[-\pi,\pi]$ (this is the Weierstrass $M$-test). Each $f_n$ is continuous by (a), and a uniform limit of continuous functions is continuous, so $f$ is continuous on $[-\pi,\pi]$. $\square$

## (b) The differentiated series need not converge

Take $a_m=1/m^2$, so $\sum a_m$ converges absolutely. At $x=0$,
$$\sum_{m=1}^\infty ma_m\cos(m\cdot0)=\sum_{m=1}^\infty\frac1m,$$
which diverges. So $\sum ma_m\cos mx$ need not converge at every point of $[-\pi,\pi]$.

In fact it can diverge at every point. Let $a_m=2^{-k}$ if $m=2^k$ ($k\ge0$) and $a_m=0$ otherwise; then $\sum|a_m|=2$. The non-zero-coefficient terms of the differentiated series are $c_k=\cos(2^kx)$. If the series converged at $x$ its terms would tend to $0$, so $c_k\to0$; but $c_{k+1}=2c_k^2-1\to-1$, a contradiction. So for this choice $\sum ma_m\cos mx$ converges for no $x\in[-\pi,\pi]$. $\square$

## Final answers

- (a) f_n' = sum_{m<=n} m a_m cos mx by finite linearity and the chain rule (one-sided at +-pi).
- (b) f is continuous: uniform convergence by the M-test with M_m=|a_m|.
- (b) Counterexample: a_m = 1/m^2, differentiated series at x=0 is the harmonic series, divergent. Stronger: a_{2^k}=2^{-k}, all other a_m=0, diverges for every x.

## Check output (IB_analysis-ii_sheet-2_qx63_check.py)

```
PASS termwise derivative incl. endpoints, harmonic divergence at 0, cos(2^k x) terms not null
```

Confidence: high.

Exposure: none.
