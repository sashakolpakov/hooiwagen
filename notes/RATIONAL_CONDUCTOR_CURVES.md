# Recovering conductor lines from a rational curve

Let $n\ge 8$ be a power of two. Put $X=\zeta_{2n}$, $Y=X^2$,
$K=\mathbb Q(X)$, $F=\mathbb Q(Y)$, and $E=\mathbb Q(Y^2)$.
The generator of $F/E$ sends $Y$ to $-Y$ and is denoted by
$\tau$. Write a physical word as $a+Xb$, with $a,b\in F$. Its
$F$-line has slope $z=[a:b]\in\mathbb P^1(F)$. Multiplication by
$X$ acts by the projective involution $J[a:b]=[Yb:a]$.

## One arbitrary lower-field parameter

Let $R(T)=A(T)/B(T)\in F(T)$ be a known nonconstant rational function
of degree $d$, written as a pair of coprime homogeneous binary forms
of the same degree. Suppose a word has slope $R(t)$ and its rotation
has slope $R(s)$, for two unknown parameters $t,s\in\mathbb P^1(E)$.
One can list every such slope using number-field arithmetic of
polynomial complexity in $d$, the field degree and the written input
size. There are at most $2d^2$ slopes. The sizes of $s,t$ need no
prior bound. For each returned slope, intersect its $F$-line with the
original lattice by exact linear algebra and price that child in the
original metric. These child calls are separate costs. The theorem
requires the **same input curve** to contain both orientations.

To prove finiteness, let $Z=\operatorname{Res}_{F/E}\mathbb P^1$. The
parameter map $\mathbb P^1_E\to Z$ has components
$(R(T),R^\tau(T))$ after base change to $F$. Its image $C$ is a
geometrically integral curve. Over $E$, its function field embeds in
$E(T)$. Lüroth's theorem identifies its smooth projective
normalization with $\mathbb P^1_E$.

On $Z$, the fixed scheme of $J$ has geometric length four, since the
two factor involutions each have two distinct fixed points. A point
defined over an extension $D/E$ of degree at most two would give a
finite slope with square $Y$ over the compositum $FD$. This would
put $K=F(\sqrt Y)$ inside $FD$. The extension $K/E$ is cyclic
quartic. The automorphism $X\mapsto X^{1+n/2}$ generates it. The
compositum of two quadratic extensions of $E$ has exponent at most
two. Thus $J$ has no fixed point of degree one or two on $Z$.
If $JC=C$, the induced automorphism on the normalization
would be an involution in $\operatorname{PGL}_2(E)$, with a fixed
point over an extension of degree at most two. It cannot act as the
identity since $Z^J$ is finite. The normalization map sends its fixed
point to a fixed point on $Z$, giving a contradiction. Hence $C$
and $JC$ have finite intersection.

For an explicit algorithm, solve on $\mathbb P^1\times\mathbb P^1$
the two equations
$$
 A(t)A(s)-Y B(t)B(s)=0,\qquad
 A^\tau(t)A^\tau(s)+Y B^\tau(t)B^\tau(s)=0 .
$$
Their joint geometric locus maps into $C\cap JC$ with finite fibers.
Each equation has bidegree $(d,d)$, so the number of ordered parameter
pairs counted with multiplicity is at most $2d^2$. Extract the
$E$-rational pairs using resultants, univariate number-field
factorization and exact substitution. Include the charts $t=\infty$,
$s=\infty$, and their intersection. Homogeneous coordinates also
include $R(t)=\infty$ when the finite parameter is a pole. Filter
repeated and extraneous projection roots by both original equations.
This algorithm works over $E$ by taking the two $E$-coordinates
of the first displayed equation before elimination.

If an image equation is needed, eliminate the homogeneous parameter
from $z_1B(t)-z_0A(t)$ and $w_1B^\tau(t)-w_0A^\tau(t)$, using affine
coordinates $z=z_1/z_0$, $w=w_1/w_0$. Its resultant cuts out the
geometric image because the parameter is projective and neither
homogeneous pair has a base point. Over $F$, take the reduced
squarefree equation on the projective product. The resultant before
squarefree reduction can be a power, with exponent the generic degree
of the parameter map onto $C$. The two projection degrees of $C$
are both $d$ divided by this generic degree. This also explains why
repeated implicit factors do not provide additional lines.

### More than one upper-field coordinate

The same pair bound holds in $K^r$ with $r$ arbitrary. Use a projective
parameter vector $v(t)$ with $2r$ components over $F$, common degree
$d$ and no projective base point. Apply $J$ to each conductor pair.
An eigenline over $FD$ would have eigenvalue whose square is $Y$.
The degree-two obstruction still rules out both a pointwise fixed
rational parameter curve and a nontrivial involution on its
normalization. The two orientations satisfy the $E$-components of
$v(t)\wedge Jv(s)=0$. Their common zero locus is finite. Choose one
nonzero equation and a second linear combination sharing none of its
irreducible factors. For example, use coefficients $1,u,u^2,\ldots$
over successive integers $u$ and test the gcd. Each factor rules out
at most one less than the number of input equations in possible
values of $u$. Two bidegree-$(d,d)$ equations then give the same
bound $2d^2$. Check every candidate against all original equations.
This extension recovers a single $F$-line in the original module.

## A native cubic example

The fixture at $n=8, p=257, \omega=2$ uses nineteen deliberately
constructed integral words in the native prime ideal. The controls are
the positive integers $1,\ldots,19$. Normalizing the actual words to
their slopes $u+Yv$ gives the curve
$$
 R(t)=t+Y P(t),\qquad P(t)=-(t^3+8)/16 .
$$
Four records determine $P$ by interpolation and the other fifteen
satisfy it. The bidegree-$(1,1)$ evaluation matrix has full rank
four. The bidegree-$(3,3)$ matrix has rank fifteen of sixteen. Exact
rank witnesses come from reduction to a split prime. For the cubic
upper bound there is the equation
$(z-w)/(2Y)=P((z+w)/2)$. All nineteen source lines were priced
individually and the cheapest had squared length six.

With $S=t+s, Q=ts, i=Y^2$, the two joint equations are
$$
 256Q+i\{Q^3+8(S^3-3SQ)+64\}=0,\qquad
 Q(S^2-2Q)+8S+16=0 .
$$
The exact resultant in $S$ has degree nine and its only root in
$E=\mathbb Q(i)$ is $-2$. Specialization gives $Q=0$. Neither
orientation can have parameter infinity, since the polynomial curve
has one pole and $R(t)=0$ has no $E$-parameter. The two recovered
pairs $(-2,0)$ and $(0,-2)$ give two four-dimensional native child
calls. Both return squared length five with the original prime equation
verified. An unrestricted original search, run last at the recovered
cap, finds sixteen minima. Neither winning parameter belongs to the
nineteen input records. The curve was constructed to exhibit the
nonlinear readout. The example does not provide an acquisition rule
that finds a winning curve from an arbitrary ideal.

Run `python3 experiments/rational_conductor_curves.py` with SymPy and
python-flint. Separately, on the earlier eight degree-eight inputs
$(p=17,97,113,241,337,577,881,3217)$ and seven degree-sixteen inputs
$(p=257,577,1153,4993,47809,99713,65537)$, we tested the simpler
map $(a,b)\mapsto(a^3,b^3)$ on pairs of LLL rows strictly above the
LLL incumbent, with four relative rotations. Exact number-field cube
roots and original child prices yielded no additional minimum line
beyond the degree-one menu on those fifteen inputs.

## Scope for a recovered equation

If a whole tape supplies only a Hermitian equation $G$ of odd
bidegree $(d,d)$, then $G$ and $J^*G$ are linearly independent
over $E$. The square of the linear lift acts by
$(-Y^2)^d$, a nonsquare in $E$ because $-1$ is a square in
$E$ and $Y^2$ generates the quadratic extension by a square root.
The reduced intersection may nevertheless have a common curve. On
dividing both equations by their full common divisor, the coprime
residual equations give a finite list away from that divisor.
For instance, a union of a subline and its $J$-translate is already
$J$-stable, and multiplying its equation by another $(1,1)$ form
gives an odd-degree example with infinitely many admissible slopes.
Knowing that a word is on the union with its rotation can leave the
two orientations on different components. A guarantee that both lie
on one specified rational component yields the finite readout proved
above.

There is a further geometric test on a common component in the
rank-one setting. Suppose it is geometrically integral and defined
over $E$. The four geometric points of $Z^J$ form one closed point of
degree four over $E$, since none has degree one or two. If the
component is invariant, the involution on its normalization is
nontrivial. Every fixed point upstairs maps to the degree-four point,
so the number $r$ of its geometric fixed points is a multiple of
four. Riemann–Hurwitz gives $r=2g+2-4g'$, with $g$ the geometric
genus of the normalization and $g'$ the quotient genus. Thus an
individually invariant component must have odd geometric genus.
Even-genus components cannot be individually invariant, though two
of them can be exchanged. Geometric components that are permuted by
field conjugation have their $E$-rational points on intersections
with conjugate components, a finite set for a reduced curve.

When the graph contains sufficiently many actual multiples of one minimum, its subline can be recovered as a factor even if the entire learned equation is invariant under rotation. [Expanded conductor sublines](EXPANDED_CONDUCTOR_SUBLINES.md)
