# IB/analysis-ii/sheet-2/qx01

## Source locator
archive: private/raw/sheets/IB/analysis-ii/2026-27/sheet-2.pdf
pages: [2, 3]
original_question: Supplement

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
\textbf{Supplement: A proof of Lebesgue’s theorem on the Riemann integral.} Let $f:[a,b]\to\mathbb{R}$ be bounded. Recall that Lebesgue’s theorem says that \emph{$f$ is Riemann integrable on $[a,b]$ if and only if the set $\mathcal{D}_f$ of points in $[a,b]$ where $f$ is discontinuous has Lebesgue measure zero.} (By definition, a set $\mathcal{D}\subset\mathbb{R}$ has Lebesgue measure zero if for every $\epsilon>0$, there is a countable collection of open intervals $I_j=(a_j,b_j)$ such that $\mathcal{D}\subset\cup_{j=1}^\infty I_j$ and $\sum_{j=1}^\infty|I_j|<\epsilon$, where $|I_j|=b_j-a_j$.)

As an optional exercise, prove this theorem by completing the outline below. We shall use the notation as in lectures, so $U(P,f)$, $L(P,f)$ denote the upper and lower sums for $f$ relative to a partition $P$ of $[a,b]$.
\begin{enumerate}
\item[(a)] Show that $y\in\mathcal{D}_f\cap(a,b)$ (i.e. $y$ is an interior discontinuity) if and only if there exists $\epsilon=\epsilon_y>0$ such that $\sup_I f-\inf_I f>\epsilon$ for every open interval $I\subset[a,b]$ with $y\in I$. Hence $\mathcal{D}_f\cap(a,b)=\cup_{j=1}^\infty E_j$, where $E_j=\{y\in(a,b):\sup_I f-\inf_I f>j^{-1}\text{ for every open interval }I\text{ with }y\in I\}$.
\item[(b)] Suppose that $f$ is Riemann integrable. We wish to show that $\mathcal{D}_f$ has Lebesgue measure zero. It suffices to show that $E_j$ has Lebesgue measure zero for each $j$. Why? Fix $j$, let $\epsilon>0$ and choose a partition $P=\{a=a_0<a_1<\ldots<a_n=b\}$ such that $U(P,f)-L(P,f)<j^{-1}\epsilon$. Let $K=\{k:E_j\cap(a_k,a_{k+1})\ne\emptyset\}$. Then $E_j\setminus\{a_0,a_1,\ldots,a_n\}\subset\cup_{k\in K}(a_k,a_{k+1})$. Show that $\sum_{k\in K}(a_{k+1}-a_k)<\epsilon$. Deduce that $E_j$ has Lebesgue measure zero.
\item[(c)] For the converse we need the following general fact: If $I_j\subset\mathbb{R}$ are open intervals and $(c,d)\subset\cup_{j=1}^\infty I_j$, then $d-c\le\sum_{j=1}^\infty|I_j|$. To prove this, first show using the Bolzano–Weierstrass theorem that for any $\widetilde{c},\widetilde{d}$ with $c<\widetilde{c}<\widetilde{d}<d$, there is a finite number $N\in\mathbb{N}$ such that $[\widetilde{c},\widetilde{d}]\subset\cup_{j=1}^N I_j$. Then verify that $\widetilde{d}-\widetilde{c}\le\sum_{j=1}^N|I_j|\le\sum_{j=1}^\infty|I_j|$, and conclude that $d-c\le\sum_{j}^\infty|I_j|$.
\item[(d)] Suppose that $\mathcal{D}_f$ has Lebesgue measure zero. Let $\epsilon>0$, and choose open intervals $I_j\subset\mathbb{R}$, $j=1,2,\ldots$, with $\mathcal{D}_f\subset\cup_{j=1}^\infty I_j$ and $\sum_{j=1}^\infty|I_j|<\epsilon$. Let $F=[a,b]\setminus\cup_{j=1}^\infty I_j$.

Show that there exists $\delta>0$ such that the following holds: $x\in F$, $y\in[a,b]$, $|x-y|<\delta\Rightarrow |f(x)-f(y)|<\epsilon$. [This is a strengthening of the theorem we proved in lecture that a continuous function on a closed, bounded interval (or more generally on a compact metric space) is uniformly continuous, but the same contradiction argument we used in fact works here.]

Let $P=\{a=a_0<a_1<a_2\ldots<a_n=b\}$ be any partition of $[a,b]$ such that $a_{k+1}-a_k<\delta$, and let $K=\{k:[a_k,a_{k+1}]\cap F\ne\emptyset\}$. Show that $\sup_{[a_k,a_{k+1}]}f-\inf_{[a_k,a_{k+1}]}f\le2\epsilon$ for each $k\in K$. Show further that for each $k\notin K$, $(a_k,a_{k+1})\subset\cup_{j=1}^\infty I_j$ and hence $(a_k,a_{k+1})\subset\cup_{j=1}^\infty I_j\cap(a_k,a_{k+1})$. Conclude using (c) that $U(P,f)-L(P,f)<2(b-a+\sup_{[a,b]}|f|)\epsilon$, and hence that $f$ is Riemann integrable on $[a,b]$.
\end{enumerate}
```
