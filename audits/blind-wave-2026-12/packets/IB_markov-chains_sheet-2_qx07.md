# IB/markov-chains/sheet-2/qx07

## Source locator
archive: private/raw/sheets/IB/markov-chains/2012-13/sheet-2.pdf
pages: [3]
original_question: 15

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
Let $P=(p_{ij})$ be the transition matrix of an irreducible finite-state Markov chain, with all entries rational numbers. A class of $n$ children plays a game of successive rounds. Each child starts with some number of gumdrops.

Suppose that at the end of a round child $i$ has $m_i$ gumdrops. The teacher then hands out gumdrops so that each child has $n_i$ gumdrops, where $n_i$ is the least number not below $m_i$ such that $p_{ij}n_i$ is an integer, for every $j$. Finally, for each $i$ and $j$, child $i$ passes $p_{ij}n_i$ gumdrops to child $j$.

Carry out this algorithm when $n=3$,
\[
P=\begin{pmatrix}\tfrac13&\tfrac13&\tfrac13\\0&\tfrac13&\tfrac23\\\tfrac23&0&\tfrac13\end{pmatrix}
\]
and each of the 3 children starts with 3 gumdrops. You should find that the algorithm terminates after 3 rounds.

What do the final numbers of gumdrops tell you about the Markov chain?

Prove that the algorithm always terminates in a finite number of rounds.
```
