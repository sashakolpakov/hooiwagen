# Recovering a common origin from two observed anchors

Let $X$ be a primitive $2n$-th root, with dyadic $n\ge8$, $Y=X^2$,
$F=\mathbb Q(Y)$ and $E=\mathbb Q(Y^2)$. Write $[g]$ for the
$F$-line of a nonzero physical word $g$. Rotation $J$ sends $[g]$
to $[Xg]$. Define
$$
 C_g=\{[(1+tX)g]: t\in E\}\ \cup\ \{[Xg]\}.
$$
The pencil is reciprocal. Indeed $(1+tX)(1-tX)=1-t^2Y$ belongs
to $F^\times$, since $Y$ is nonsquare in $F$. The point at infinity
is reciprocal because $X^2\in F^\times$. Thus $[g]\in C_f$ if
and only if $[f]\in C_g$. Two input anchors $g,h$ lying in $C_f$
determine at most two candidate origin lines whenever $[g]\ne[h]$.
Their energies can exceed the energy sought.

## Exact readout

Write $g/h=a+Xb$ with $a,b\in F$. When $b\ne0$ decompose
$a/b=u+Yv$, $u,v\in E$. For two finite parameters of a common origin,
$$
 [g/h]=[(1+tX)/(1+sX)]=[(1-tsY)+(t-s)X] .
$$
For $u\ne0$, it follows that $t-s=1/u$ and $ts=-v/u$. A common origin
exists exactly when $1-4uv$ is square in $E$. Recover $t+s$ by division
of a square root by $u$, try both signs, then compute $[g/(1+tX)]$.
A projective intersection handles poles and $u=0$ directly.

In physical pairs $(a,b)$ for $a+Xb$, the membership test
$x\in C_g$ uses $r=[g,x]$, $s=[Jg,x]$, where the brackets on
a pair of columns denote its determinant. With $\tau(Y)=-Y$ the
condition is $r\tau(s)-s\tau(r)=0$. Substitute $x=Tg+U Jg$ in the
analogous condition for $C_h$ and take the coefficient of $Y$
over $E$. The result is a homogeneous binary quadratic. Factor it
over $E$, retain the projective roots including $[1:0]$, and check
both original incidences. For each surviving line, intersect it by
HNF with the original prime lattice and use the original metric.

For completeness, $C_g=C_h$ exactly when $[g]=[h]$. Divide by $h$
and set $k=g/h$. Coincidence would put both $[k]$ and $[Xk]$ in $C_1$.
Their pair slopes are $z,Y/z$. Both being in $\mathbb P^1(E)$ forces
$z=0$ or $\infty$ because $Y\notin E$. The first case gives
$C_k=C_X$, which differs from $C_1$ since its finite pair slopes
belong to $Y E$. The second gives $[k]=[1]$. Coincident pairs
provide the whole common pencil and are counted separately. All
noncoincident pairs, including tangencies and empty intersections,
cost one degree-two calculation. The original child minimizations
are additional work. Coverage requires two suitably placed anchors
from an affordable input pool.

## Fifteen-input LLL comparison

Use the least positive root of order $2n$, exact Gram LLL with the
same parameters as the earlier rotated-subline replay, and all rows
strictly longer than its shortest row. Each distinct pair of row
indices gets four orientation trials, independently choosing the row
or its $X$-rotation. Other signed rotations supply the same oriented
pencils because $X^2$ is an $F$-scalar. The table counts every pair,
including coincident ones. Each distinct recovered or source line
is priced once. A new winning line lies outside every rotated source
line. The unrestricted native minimum is computed after the line
prices.

| $n$ | $p$ | LLL cap | $\mu$ | Rows | Pairs | Coincident | Isolated roots | Origin lines | All line prices | Winning lines | New |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 17 | 3 | 3 | 1 | 0 | 0 | 0 | 0 | 2 | 0 | 0 |
| 8 | 97 | 4 | 4 | 2 | 4 | 2 | 4 | 2 | 2 | 0 | 0 |
| 8 | 113 | 5 | 5 | 1 | 0 | 0 | 0 | 0 | 2 | 0 | 0 |
| 8 | 241 | 5 | 5 | 1 | 0 | 0 | 0 | 0 | 2 | 0 | 0 |
| 8 | 337 | 6 | 6 | 2 | 4 | 0 | 4 | 4 | 8 | 2 | 2 |
| 8 | 577 | 6 | 6 | 3 | 12 | 2 | 12 | 6 | 8 | 2 | 2 |
| 8 | 881 | 7 | 7 | 1 | 0 | 0 | 0 | 0 | 2 | 0 | 0 |
| 8 | 3217 | 11 | 11 | 6 | 60 | 20 | 80 | 4 | 4 | 2 | 0 |
| 16 | 257 | 3 | 3 | 3 | 12 | 2 | 20 | 4 | 4 | 0 | 0 |
| 16 | 577 | 4 | 4 | 6 | 60 | 2 | 48 | 16 | 16 | 2 | 2 |
| 16 | 1153 | 4 | 4 | 6 | 60 | 30 | 60 | 2 | 2 | 2 | 0 |
| 16 | 4993 | 4 | 4 | 3 | 12 | 2 | 12 | 6 | 8 | 2 | 2 |
| 16 | 47809 | 9 | 8 | 9 | 144 | 2 | 64 | 28 | 38 | 2 | 2 |
| 16 | 99713 | 8 | 8 | 11 | 220 | 24 | 272 | 12 | 14 | 2 | 0 |
| 16 | 65537 | 5 | 5 | 12 | 264 | 132 | 264 | 2 | 2 | 0 | 0 |

At $p=47809$, the initial cap was nine. Rows 3 and 7 have original
costs ten and ten and individual line minima ten and nine. The two
unrotated rows give the original word
$$
 X^3-X^4+X^5+X^6-X^8+X^9-X^{12}+X^{14}
$$
of squared length eight. Their respective source parameters at this
origin are $1+Y^2$ and $Y^2$. The earlier test intersecting
$\mathbb P(Ev+Ew)$ with its own rotation was also run on **all sixteen
LLL rows**. Its 480 relative-rotation trials yielded 108 root
occurrences, 22 distinct lines and best cost nine. A direct difference
of rows 2 and 15 also gives cost eight on this fixture. The comparison
separates the two intersection rules. It supplies no advantage over
the full signed-pair-sum menu on this prime.

## Degree 64 at the previous four-anchor hit

At $p=70657,\ \omega=315$, keep exactly the previous pool of 129 native
anchors of grade six. Its construction scans 575,424 candidate heavy
halfwords against the prescribed light forms and checks 41,728 lower
halfwords for pure axes. Test the same four orientations for every
unordered pair. The 33,024 trials include two coincident pairs and
return 64 isolated roots on 34 distinct origin lines. With the source
lines there are 288 distinct lines to check.

The degree-64 check prices membership at grade five. The halfword
tables at grades three and four contain 615,104 records in total,
including the magnitude-two words. On a mixed grade-five word the
lighter half has energy one or two. Normalize that half by a common
signed lower-field rotation, then price both orders against all 33
light shapes and the existing heavy table. All 18,942 projective
lookups miss. Both pure-axis checks are also empty. Independent
original counting gives zero at grades one through four and 2,688
words at grade five. The two-anchor rule misses this shell. The
earlier four-anchor intersection reaches three of its 21 signed
rotation orbits. [Four-anchor comparison](FOUR_ANCHOR_SUBLINE_SEARCH.md)

Run the default replay for the fifteen-input panel and pass
`--degree64` for the larger case. Both calculations use exact number-field roots. [Replay](../code/experiments/reciprocal_anchor_origins.py)

A learned polynomial on a larger window can reveal the same origin before the two anchors are identified. [Expanded conductor sublines](EXPANDED_CONDUCTOR_SUBLINES.md)
