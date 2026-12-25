# IB/markov-chains/sheet-1/qx08 — blind solution

Original page checked (sheet p. 3, Q13): the transcription is faithful; the answer printed in (a) has a stray ")". "Wins 8 pounds" means "his fortune reaches 8". Take $0<p<q$ (if $p=0$ every probability is 0). Let $r=q/p>1$. Bets are independent, so for each strategy the fortune is a Markov chain on $\{0,\dots,8\}$ with 0 and 8 absorbing.

**(a) Timid.** Let $h_i=P_i(\text{hit }8\text{ before }0)$. Conditioning on the first bet, $h_i=ph_{i+1}+qh_{i-1}$ for $1\le i\le 7$, with $h_0=0$, $h_8=1$. So $p(h_{i+1}-h_i)=q(h_i-h_{i-1})$, giving $h_{i+1}-h_i=r^ih_1$ and $h_i=h_1\frac{r^i-1}{r-1}$. The condition $h_8=1$ fixes $h_1$, so
$$h_i=\frac{r^i-1}{r^8-1},\qquad h_3=\frac{(q/p)^3-1}{(q/p)^8-1}.$$
The boundary-value problem has this one solution, so $h$ is it.

**(b) Bold.** The stake at fortune $i$ is $\min(i,8-i)$. From 3 he stakes 3: to 6 (prob. $p$) or 0. From 6 he stakes 2: to 8 ($p$) or 4 ($q$). From 4 he stakes 4: to 8 ($p$) or 0 ($q$). The winning paths are $3\to6\to8$ and $3\to6\to4\to8$, so
$$P=p\cdot p+p\cdot q\cdot p=p^2+pqp=p^2(1+q).$$

**(c)** For $p=2/5$, $r=3/2$:
timid $=\dfrac{19/8}{6305/256}=\dfrac{608}{6305}\approx0.0964$; bold $=\dfrac4{25}\cdot\dfrac85=\dfrac{32}{125}=0.256$. Bold is better.

For any $0<p<q$: $p=\frac1{1+r}$, $q=\frac r{1+r}$, so bold $=\frac{1+2r}{(1+r)^3}$. Bold > timid iff $(1+2r)(r^8-1)>(r^3-1)(1+r)^3$. Dividing by $(r-1)(r+1)>0$ this is
$$(1+2r)(1+r^2)(1+r^4)>(r^2+r+1)(1+r)^2 .$$
Left side: $1+2r+r^2+2r^3+r^4+2r^5+r^6+2r^7$. Right side: $1+3r+4r^2+3r^3+r^4$. The difference is
$$r\,(2r^6+r^5+2r^4-r^2-3r-1).$$
For $r>1$, $2r^6+r^5+2r^4>5r^4>5r^2>r^2+3r+1$, so it is strictly positive. Hence bold is strictly better for every $0<p<\frac12$. (At $p=q$ both equal $3/8$.)

**(d)** From 3 he stakes 1: to 4 ($p$) or 2 ($q$). From 4 he stakes 4: to 8 ($p$) or 0. From 2 he stakes 2: to 4 ($p$) or 0. He never returns to 3. The winning paths are $3\to4\to8$ and $3\to2\to4\to8$:
$$P=p\cdot p+q\cdot p\cdot p=p^2+p^2q ,$$
exactly the probability in (b), for every $p$. So the bold strategy is not the only strategy achieving this value: a cautious first bet costs nothing.

## Final results
- (a) $\frac{(q/p)^3-1}{(q/p)^8-1}$; (b) $p^2+p^2q$.
- (c) $p=2/5$: $608/6305\approx0.096$ against $32/125=0.256$; bold strictly better for all $0<p<q$.
- (d) $p^2+p^2q$, equal to (b).

## Check output (IB_markov-chains_sheet-1_qx08_check.py)
```
p=2/5: timid 608/6305 0.0964314036478985 bold 32/125 modified 32/125
optimal value from 3 at p=2/5 (integer stakes): 0.25600000000000006
simulated modified strategy 0.25459
ok
```

## Confidence
High.
