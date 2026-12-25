# IB/markov-chains/sheet-1/qx13

## Source locator
archive: private/raw/sheets/IB/markov-chains/2006-07/sheet-1.pdf
pages: [3]
original_question: 14

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
A random sequence of non-negative integers $(F_n)_{n\ge0}$ is obtained by setting $F_0=0$ and $F_1=1$ and, once $F_0,\ldots,F_n$ are known, taking $F_{n+1}$ to be either the sum or the difference of $F_{n-1}$ and $F_n$, each with probability $1/2$. Is $(F_n)_{n\ge0}$ a Markov chain? By considering the Markov chain $X_n=(F_{n-1},F_n)$, find the probability that $(F_n)_{n\ge0}$ reaches $3$ before first returning to $0$.

Draw enough of the flow diagram for $(X_n)_{n\ge0}$ to establish a general pattern. Hence, using the strong Markov property, show that the hitting probability for $(1,1)$, starting from $(1,2)$, is $(3-\sqrt{5})/2$. Deduce that $F_n\to\infty$ as $n\to\infty$.
```
