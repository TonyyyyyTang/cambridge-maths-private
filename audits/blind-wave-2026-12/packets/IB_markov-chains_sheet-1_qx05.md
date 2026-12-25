# IB/markov-chains/sheet-1/qx05

## Source locator
archive: private/raw/sheets/IB/markov-chains/2012-13/sheet-1.pdf
pages: [1]
original_question: 3

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
Let $X_0$ be a random variable with values in a countable set $I$. Let $Y_1,Y_2,\ldots$ be a sequence of independent random variables, uniformly distributed on $[0,1]$. Suppose we are given a function
\[
G:I\times[0,1]\to I
\]
and define inductively for $n\ge0$
\[
X_{n+1}=G(X_n,Y_{n+1}).
\]
Show that $(X_n)_{n\ge0}$ is a Markov chain and express its transition matrix $P$ in terms of $G$. Can all Markov chains be realized in this way? How would you simulate a Markov chain using a computer?
```
