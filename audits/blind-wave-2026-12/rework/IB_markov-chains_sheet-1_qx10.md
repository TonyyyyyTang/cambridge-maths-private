# IB/markov-chains/sheet-1/qx10: blind solution

Let $H$ be the honeycomb graph and $H'$ the graph obtained from it by replacing each edge by a path of three edges (two new vertices of degree 2). The picture shows $H'$, not $H$, inside $\mathbb Z^2$. The argument is: $\mathbb Z^2$ recurrent $\Rightarrow$ $H'$ recurrent (theorem) $\Rightarrow$ $H$ recurrent (watch the walk on $H'$ only at honeycomb vertices).

**Step 1: $H'$ is $\mathbb Z^2$ with edges deleted.** For $k,l\in\mathbb Z$ take as honeycomb vertices
$$A=(8k,4l),\quad B=(8k+1,4l+2),\quad C=(8k+4,4l+2),\quad D=(8k+5,4l),$$
and join them by the grid paths of length 3 in the diagram:

- $(8k,4l)\to(8k,4l\pm1)\to(8k+1,4l\pm1)\to(8k+1,4l\pm2)$ (zigzag of $A$'s and $B$'s);
- $(8k+5,4l)\to(8k+5,4l\pm1)\to(8k+4,4l\pm1)\to(8k+4,4l\pm2)$ (zigzag of $D$'s and $C$'s);
- the straight horizontal paths from $(8k+1,4l+2)$ to $(8k+4,4l+2)$, and from $(8k+5,4l)$ to $(8k+8,4l)$.

The zigzags use only $x\equiv0,1$ or $x\equiv4,5\pmod 8$, and the interior points of the horizontal paths have $x\equiv2,3,6,7$; so the paths meet only at honeycomb vertices. Each honeycomb vertex has three paths: up and down its zigzag, and one horizontal one, which alternates between right and left along the zigzag. That is the honeycomb: placing $A,B,C,D$ at $(3k,\sqrt3\,l)$, $(3k+\frac12,\sqrt3(l+\frac12))$, $(3k+\frac32,\sqrt3(l+\frac12))$, $(3k+2,\sqrt3\,l)$ gives the vertices of the regular hexagonal tiling of side 1, with paths corresponding exactly to its edges. So deleting from $\mathbb Z^2$ all edges on none of these paths leaves $H'$ together with isolated vertices, which a walk started in $H'$ never sees.

**Step 2: $H'$ is recurrent.** Simple random walk on $\mathbb Z^2$ is recurrent (Pólya). By the theorem, random walk $(X_n)$ on $H'$ started at a honeycomb vertex $i$ is recurrent. $H'$ is connected, so the walk is irreducible, and almost surely it visits every vertex of $H'$ infinitely often.

**Step 3: the walk seen at honeycomb vertices.** Let $T_0=0$ and let $T_{r+1}$ be the first $n>T_r$ at which $X_n$ is a honeycomb vertex *different from* $X_{T_r}$. By Step 2 every $T_r$ is finite almost surely. Put $Y_r=X_{T_r}$. By the strong Markov property $(Y_r)$ is a Markov chain on the vertices of $H$. From a honeycomb vertex $v$, $X$ must next reach a different honeycomb vertex at the end of one of the three paths out of $v$; these paths have equal length 3 and the walk leaves $v$ along each with probability $\frac13$, so permuting the three legs preserves the law of the walk until then. Hence each of the three neighbours of $v$ in $H$ is reached first with the same probability, which is $\frac13$. So $(Y_r)$ is exactly the simple random walk on $H$ from $i$.

(Returns of $X$ to $v$ before reaching a neighbour are ignored by $Y$. So a return of $X$ to $i$ is not by itself a return of $Y$, which is why the next line is needed.)

**Step 4: conclusion.** Let $j$ be a neighbour of $i$ in $H$. Almost surely $X$ visits $j$ and, at some later time, $i$. Let $n$ be the first visit to $i$ after the first visit to $j$. Since $X$ is not at $i$ between these two visits, the last honeycomb vertex $u$ visited before time $n$ satisfies $u\ne i$. If $T_{r}$ is the last of the times $T_0,T_1,\dots$ before $n$, then $Y_r=u$ (every honeycomb vertex visited in $[T_r,n)$ equals $Y_r$, otherwise there would be a further $T$ before $n$), so $n$ is the first time after $T_r$ at a honeycomb vertex other than $Y_r$, i.e. $n=T_{r+1}$ and $Y_{r+1}=i$. Hence $Y_r=i$ for some $r\ge1$ with probability 1. So the random walk on the honeycomb is recurrent (at $i$, and, $H$ being connected, at every vertex). $\qquad\blacksquare$

**Why care is needed.** The theorem gives recurrence of the walk on the graph drawn, $H'$, whose degree-2 vertices are not in $H$. Equal path lengths matter: with unequal lengths the embedded walk would not be the uniform one.

**Cross-check by another embedding.** Delete from $\mathbb Z^2$ each vertical edge $(x,y)(x,y+1)$ with $x+y$ odd. The result is the "brick wall": every vertex has degree 3 and every face is a $2\times1$ brick with 6 edges, so it is isomorphic to the honeycomb with no added vertices. The theorem then gives the result directly.

## Final results
- Honeycomb with every edge trisected is a subgraph of $\mathbb Z^2$, hence recurrent.
- Its walk observed at successive distinct honeycomb vertices is the simple random walk on the honeycomb (probabilities $\frac13$), hence the honeycomb walk is recurrent.

## Check output (`IB_markov-chains_sheet-1_qx10_check.py`)
```
embedding = honeycomb, legs of length 3 disjoint, exit prob 1/3; spheres [1, 3, 6, 9, 12, 15, 18, 21, 24, 27, 30]
```

## Confidence
High. The recurrence of simple random walk on the square grid is quoted as a standard result.
