# Blind rework: IB/markov-chains/sheet-2/q04

Notation: $a_j\ge0$, $\sum a_j=1$; $J=\sup\{j:a_j>0\}\in\{0,1,\dots,\infty\}$; $A_i=\sum_{j\ge i}a_j$; $\mu=\sum_jja_j=\sum_{i\ge1}A_i\in[0,\infty]$; $m_i=E_i[\text{return time to }i]$.

**Classes.** From $i\ge1$ the chain can go down $i\to i-1\to\cdots\to0$ (as $1-r>0$), and only moves from $0$ go up. From $0$ it can reach $j$ iff $j\le k$ for some $k$ with $a_k>0$, i.e. iff $j\le J$ ($j<\infty$).
- $C=\{i:0\le i\le J\}$ (all states if $J=\infty$) is a closed communicating class.
- If $J<\infty$, each $i>J$ is a class $\{i\}$ on its own: on leaving $i$ the chain is at $i-1\ge J$, and thereafter it stays in $\{0,\dots,i-1\}$, as up-jumps from $0$ reach at most $J<i$. So it never returns.

**States $i>J$.** Return to $i$ occurs only through the holding step, so $P_i(T_i<\infty)=p_{ii}=r<1$: **transient**, $m_i=\infty$.

**State 0.** From $j\ge1$ the time to reach 0 is a sum of $j$ independent geometric variables with parameter $1-r$, so it is a.s. finite with mean $j/(1-r)$. Hence $0$ is always **recurrent**, and so is $C$, with
$$m_0=1+\sum_ja_j\frac j{1-r}=1+\frac\mu{1-r}.$$
So $C$ is positive recurrent iff $\mu<\infty$ (automatic if $J<\infty$), and null recurrent iff $\mu=\infty$ (possible only if $J=\infty$); positive/null recurrence is a class property.

**States $1\le i\le J$, $\mu<\infty$.** Set $\pi_0=1/m_0=\dfrac{1-r}{1-r+\mu}$ and $\pi_i=\dfrac{A_i}{1-r}\pi_0=\dfrac{A_i}{1-r+\mu}$ $(i\ge1)$. This is invariant:
at $0$: $a_0\pi_0+(1-r)\pi_1=(a_0+A_1)\pi_0=\pi_0$;
at $i\ge1$: $a_i\pi_0+r\pi_i+(1-r)\pi_{i+1}=r\pi_i+(a_i+A_{i+1})\pi_0=r\pi_i+(1-r)\pi_i=\pi_i$.
Also $\sum_i\pi_i=\dfrac{1-r+\mu}{1-r+\mu}=1$. The chain on $C$ is irreducible and positive recurrent, so its invariant distribution is unique and $m_i=1/\pi_i$:
$$m_i=\frac{1-r+\mu}{A_i}=\frac{1-r+\sum_jja_j}{\sum_{j\ge i}a_j},\qquad1\le i\le J.$$
($A_i>0$ for $i\le J$.) If $\mu=\infty$, then $m_i=\infty$ for all $i$.

**Period.** Every state is aperiodic: $p_{ii}=r>0$ for $i\ge1$; if $J\ge1$, state $0$ is in the class of $1$; if $J=0$, $p_{00}=1$.

**Degenerate case $J=0$** ($a_0=1$): $0$ is absorbing, $m_0=1$ (formula agrees, $\mu=0$), all $i\ge1$ are transient.

## Final results
- $J<\infty$: $\{0,\dots,J\}$ closed, positive recurrent, aperiodic; each $i>J$ is a transient singleton class ($f_{ii}=r$), $m_i=\infty$.
- $J=\infty$: irreducible, aperiodic, recurrent; positive recurrent iff $\mu=\sum ja_j<\infty$, otherwise null recurrent with all $m_i=\infty$.
- When $\mu<\infty$: $m_0=1+\dfrac{\mu}{1-r}$, and $m_i=\dfrac{1-r+\mu}{\sum_{j\ge i}a_j}$ for $1\le i\le J$.

## Check
Exact first-step equations for the mean return times in four finite chains (independent of the invariant-measure formula), a truncated geometric chain ($J=\infty$), and return probabilities for states above $J$:
```
[1/5, 0, 3/10, 1/2] 1/3 [83/20, 83/24, 83/24, 83/15]
[0, 1/4, 1/4, 0, 1/2] 2/5 [67/12, 67/20, 67/15, 67/10, 67/10]
[0, 1] 1/7 [13/6, 13/7]
[9/10, 1/10] 3/4 [7/5, 7/2]
[2.4285714285701783, 3.399999999998244, 6.799999999996472, 13.599999999992892] [2.428571428571429, 3.4, 6.8, 13.6]
f_ii, i=2: 2/7
f_ii, i=3: 2/7
f_ii, i=4: 2/7
```
Confidence: high.
