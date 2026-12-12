# Changing the multiplier plane after a failed reciprocal-origin search

Write $K=F(X)$, $Y=X^2$, and $E=\mathbb Q(Y^2)\subset F=\mathbb Q(Y)$.
For $c\in F^\times$ the plane $E+cXE$ defines a family of physical
$F$-lines
$$
 C_f^c=\{[(1+t cX)f]:t\in E\}\cup\{[Xf]\}.
$$
Incidence remains reciprocal because $(1+t cX)(1-t cX)\in F^\times$.
Only the class of $c$ modulo $E^\times$ matters. Moreover
$C_{Xg}^c=C_g^{1/(cY)}$. Thus all odd powers $X^j$ give the original
two orientations: $X^4\in E$ and the two odd exponent classes are
represented by $X$ and $X^{-1}$.

All three experiments below use the same $n=64,\ p=70657,\ \omega=315$
input and exactly the previous 129 native anchors of squared cost six.
The initial $c=1$ reciprocal search had no grade-five hit. The
independent original count is 2,688 words at five and zero at grades
one through four. The earlier unconstrained four-anchor intersection
reaches three of the 21 signed minimum orbits. [Initial reciprocal
search](RECIPROCAL_ANCHOR_ORIGINS.md) · [Four-anchor
comparison](FOUR_ANCHOR_SUBLINE_SEARCH.md)

## What three observations say about every possible phase

Three distinct projective $F$-lines $g,h,k$ determine a unique
$E$-subline $S$. One may see this by sending the triple to $0,1,\infty$
with a projectivity over $F$. In physical coordinates take
$v=\det(k,h)g$ and $w=\det(g,k)h$. Then $S=\mathbb P(Ev+Ew)$ as a
set of $F$-lines. If $g,h,k\in C_f^c$ for **any** $c$, this subline
contains both $f$ and $Jf$, where $J$ denotes multiplication by $X$.
Conversely, if $f,Jf\in S$, the two distinct endpoints give a
presentation $S=C_f^c$ by choosing the relative scaling of their
columns. The finite readout is exactly $S\cap JS$, of size at most
two. This applies the existing three-representative uniqueness result
without fixing the phase in advance. [Subline
equations](HERMITIAN_WALK_LINES.md) · [Three-point
uniqueness](EXPANDED_CONDUCTOR_SUBLINES.md)

The replay tested every triple of distinct anchor indices and both
relative rotation parities, fixing the first parity by simultaneous
rotation. This gives $4\binom{129}{3}=1,398,016$ trials. There were
254 triples with a repeated exact $F$-line. Triples using both
parities of one index contain $g,Jg$ already; their only possible
origin lines are those two source lines, which were separately priced.

At each auxiliary split residue pair, the three observations describe
a projectivity $w=\phi(z)$ between the two readings. A necessary
condition for an origin is $\phi(z)\phi(\eta/z)=-\eta$ projectively.
Its binary discriminant must be square, with zero included. Minors
give the coefficients without division, so a bad specialization can
pass harmlessly. Across sixteen residue pairs at each of 257, 641
and 1153, the numbers of surviving triples were 318, 274 and 274.
Every surviving triple was solved over the original number field.
The 548 exact roots occupied only four lines; these and the source
lines required 258 distinct physical checks. All 16,962 halfword
lookups missed. The pure-axis cases were also empty.

Consequently, on this input **every minimum $f$ and every
$c\in F^\times$ have at most two distinct oriented source lines in
$C_f^c$**. The statement covers the whole continuum of phases and
depends on the fixed grade-six bank. [Complete triple
replay](experiments/three_anchor_origin_phases.py)

## A rational choice from just two anchors

Take two distinct inputs $g,h$. Use $z=w g+h$ for their projective
coordinate. The action of $J$ reads
$$
 \phi(w)=\frac{Aw+B}{Cw-A},\qquad
 A=\det(Jg,h),\quad B=\det(Jh,h),\quad C=\det(g,Jg).
$$
Both $B$ and $C$ are nonzero. If $A=0$, the two anchors are the two
rotation parities of the same line, a separately counted case.
For $z,Jz$ away from the two anchors, $g,h,z,Jz$ lie on one
$E$-subline exactly when $u=w/\phi(w)\in E$. This is a cross-ratio
test in coordinates sending $g,h$ to infinity and zero.

The quadratic for $w$ is
$$
 Cw^2-A(1+u)w-uB=0 .
$$
Set $L=2+4BC/A^2=t+\ell$ where $t=(L+\tau L)/2\in E$ and
$\tau\ell=-\ell$. If $t\ne0$, choose the following phase parameter
from the inputs:
$$
 u=\frac{\ell^2/4-1}{t}\in E,\qquad
 1+Lu+u^2=(u+\ell/2)^2 .
$$
The two roots are explicit. The value $u$ cannot be zero: that
would force $\ell=\pm2$ despite $\tau\ell=-\ell$. The two roots
are distinct since $u+\ell/2=0$ would imply $u=\ell=0$.
Neither root is an endpoint. For each recovered origin $z$ separately, a multiplier plane contains
both observations. Its coefficient class can be read from the
odd/even ratio of $g/z$. The construction
gives a rational selection from a generally much larger set of
admissible phases.

There were 16,512 representative oriented pairs, including one
coincident pair and one opposite pair. No remaining pair had $t=0$.
The formula returned 33,020 verified origins on 32,518 distinct
lines, all outside the source lines. Including the source controls,
there were 32,774 physical line checks, 2,163,084 halfword lookups
and 59 exact physical trials. None gave an original minimum on this
input. [Two-anchor rational-section
replay](experiments/two_anchor_rational_phases.py)

## Reusing the actual failed origins

A separate rule starts with every nonaxis line $[a+Xb]$ output by
the original failed $c=1$ run and uses $c=a/b$. Deduplicate by
$c\bmod E^\times$ and by $c\leftrightarrow1/(cY)$. The first
equivalence is checked by $c/\tau c$ and the second sends this
reading to its negative inverse. At every new phase, intersect
$C_g^c$ and $C_h^c$ for the full original pair pool including
relative rotation. Identically coincident pencils supply no finite
successor. The stabilizer proof for the original pencil also applies
here on replacing $X$ by $cX$: $(cX)^2=c^2Y\notin E$. Indeed
$c^2Y\in E$ would imply $(\tau c/c)^2=-1$, contradicting
$N_{F/E}(\tau c/c)=1$ since $i\in E$.

The 32 nonaxis outputs of the failed run yielded 16 inequivalent
phases. This first update tested 264,192 pairs, resolved 62 exact
finalists, and returned 92 isolated roots on 13 distinct lines, all
already in the original source. Feeding each returned slope back
into the same rule yielded just one additional phase. The queue
then reached a fixed point. Through closure the costs were 280,704
fixed-phase pair trials, 79 exact finalists, 17 coincident pairs,
124 isolated roots on 30 lines, and 17,952 physical lookups including
source controls. The 273 distinct physical line checks gave no
minimum. The initial $c=1$ run is charged separately above.
[Feedback replay](../code/experiments/reciprocal_origin_feedback.py)

All grade-five prices use the established complete halfword dictionaries,
with 615,104 records at grades three and four, both orders of the
children, all 33 normalized light shapes, and the original prime and
exact field-line checks. The default feedback replay gives the first
update; add `--closure` to exhaust the queue. The tests
establish a stopping point for these specific rules. Pair-only
hit acquisition outside their phase families remains open.
