# IB/statistics/sheet-1/qx19

## Source locator
archive: private/raw/sheets/IB/statistics/unresolved-footer-2008-01-22/sheet-1.pdf
pages: [1]
original_question: 1

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
(Lecture 1, unbiased estimation) Suppose $X_1,X_2$ are independent samples from $B(1,p)$. Let $T=X_1+X_2$. In cases (a)--(c) show that $\hat\theta$ is an unbiased estimator of $\theta$. Prove the statement made in case (d).

(a) $\theta=2008-p$, $\hat\theta=2008-\frac12T$.

(b) $\theta=(1-p)^2$, $\hat\theta=1$ if $T=0$ and $\hat\theta=0$ otherwise.

(c) $\theta=(1-3p)^2$, $\hat\theta=(-2)^T$.

(d) $\theta=\bigl(1-\frac12p\bigr)^{-1}$, there is no unbiased estimator of $\theta$.

\emph{Hint: Note that} $T\sim B(2,p)$ \emph{and} $\mathbb E\hat\theta(T)=(1-p)^2\hat\theta(0)+2p(1-p)\hat\theta(1)+p^2\hat\theta(2)$.

You should note from this example that an unbiased estimator can be silly (as in case (c) where $\hat\theta=-2$ when $T=1$ even though we know $\theta>0$), or may not even exist (as in case (d)).
```
