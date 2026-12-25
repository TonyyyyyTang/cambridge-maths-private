# IB/markov-chains/sheet-2/qx04

## Source locator
archive: private/raw/sheets/IB/markov-chains/2012-13/sheet-2.pdf
pages: [2]
original_question: 12

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
(Renewal theorem) Let $Y_1,Y_2,\ldots$ be independent, identically distributed random variables with values in $\{1,2,\ldots\}$. Suppose that the set of integers
\[
\{n:P(Y_1=n)>0\}
\]
has greatest common divisor $1$. Set $\mu=\mathbb E(Y_1)$. Show that the following process is a Markov chain:
\[
X_n=\inf\{m\ge n:m=Y_1+\cdots+Y_k\text{ for some }k\ge0\}-n.
\]
Determine
\[
\lim_{n\to\infty}P(X_n=0)
\]
and hence show that as $n\to\infty$
\[
P(n=Y_1+\cdots+Y_k\text{ for some }k\ge0)\to1/\mu.
\]
```
