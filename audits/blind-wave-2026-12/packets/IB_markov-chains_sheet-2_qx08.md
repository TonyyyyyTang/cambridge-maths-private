# IB/markov-chains/sheet-2/qx08

## Source locator
archive: private/raw/sheets/IB/markov-chains/2012-13/sheet-2.pdf
pages: [3]
original_question: 16

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
In Question 9 the three books were being replaced on the shelf using a \emph{move-to-front rule}. Now consider a different rule: whenever a book is retrieved from position $i$ $(\ge2)$ (from the left hand end of the shelf) then it is returned to position $i-1$. If the book at the left hand end $(i=1)$ is selected then it is returned there. This is called the \emph{transposition rule}. Show that the resulting Markov chain is reversible, with an invariant distribution $\{\pi_{123},\pi_{132},\pi_{213},\pi_{231},\pi_{312},\pi_{321}\}$ such that $\pi_{ijk}\propto\alpha_i^2\alpha_j$.

The ‘average retrieval cost’ (searching from the left hand end) is defined as
\[
\sum_{\substack{i,j,k\in\{1,2,3\}\\ i\ne j\ne k}}\pi_{ijk}(\alpha_i+2\alpha_j+3\alpha_k)
\quad\left(=1+\sum_{i\ne j}\alpha_i P(j\text{ precedes }i)\right).
\]
Show that for all $\alpha_1,\alpha_2,\alpha_3$ the transposition rule has smaller average retrieval cost than the move-to-front rule.

[\emph{Hint. Show that for the transposition rule: $P(i\text{ precedes }j)/P(j\text{ precedes }i)>\alpha_i/\alpha_j$ when $\alpha_i>\alpha_j$. Use this to show that $\alpha_jP(i\text{ precedes }j)+\alpha_iP(j\text{ precedes }i)\le2\alpha_i\alpha_j/(\alpha_i+\alpha_j)$ for all $i\ne j$.}]
```
