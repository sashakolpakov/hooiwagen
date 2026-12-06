# A coupled rank-one Schur edge has exponentially many fractional classes

A nonzero coefficient coupling at a free rank-one cyclotomic tower edge
already has a large fractional image. This explains why an algorithm
must process its arithmetic implicitly; it does not refute an efficient
quantum algorithm. The [symbolic response operators](SYMBOLIC_RESPONSES.md)
do process large periods without enumerating their classes on the
specified child metrics.

Let \(n\ge4\) be a power of two, \(F=\mathbb Q(\zeta_{2n})\),
\(F'=\mathbb Q(\eta)\) with \(\eta=\zeta_{2n}^2\),
\(R'=\mathbb Z[\eta]\), and \(d=[F':\mathbb Q]=n/2\).
Consider a positive invariant rank-one metric on the free coefficient
module, written at this edge as the relative Hermitian form

\[
H=\begin{pmatrix}A&C\\\bar C&A\end{pmatrix},
\qquad A=\bar A\in F',\quad P=C/A.
\]

Every embedding of \(H\) is positive definite. The scalar action is
\(T=\left(\begin{smallmatrix}0&\eta\\1&0\end{smallmatrix}\right)\).
Invariance gives

\[
T^*HT=H\quad\Longrightarrow\quad C=\eta\bar C,
\qquad P=\eta\bar P.
\tag{1}
\]

Assume \(C\ne0\). Define the denominator ideal

\[
\mathfrak d=\{z\in R':Pz\in R'\}.
\]

**Theorem.**

\[
\boxed{\operatorname N(\mathfrak d)\ge2^{d/2}.}
\tag{2}
\]

## Elementary norm proof

Put \(x=P\bar P=P^2/\eta\). By positive definiteness and (1),
for every embedding \(\sigma:F'\to\mathbb C\),

\[
0<\sigma(x)=|\sigma(P)|^2<1.
\]

Thus \(\beta=x(1-x)\) is nonzero and
\(0<\sigma(\beta)\le1/4\).

The element \(\eta\) is a unit. At any finite prime, (1) gives
\(v(\bar P)=v(P)\), hence \(v(x)=2v(P)\). If \(v(P)<0\),
the two summands in \(1-x\) have unequal valuations, so

\[
v(\beta)=v(x)+v(1-x)=4v(P).
\]

If \(v(P)\ge0\), then \(\beta\) is integral at that prime.
Consequently its denominator ideal is exactly \(\mathfrak d^4\).
The numerator ideal is integral and has norm at least one. Therefore

\[
\operatorname N(\mathfrak d)^{-4}
\le |\operatorname N_{F'/\mathbb Q}(\beta)|
=\prod_\sigma\sigma(\beta)
\le4^{-d}.
\]

This proves (2). No height theorem, heuristic or complexity assumption
is used. This is a mathematical proof independently checked by the
architect and Socratic audit, not a Lean formalization.

## The fractional image and dyadic branching

The relevant finite image is

\[
\frac{PR'+R'}{R'}\cong\frac{R'}{\mathfrak d},
\]

where the map is \(z\mapsto Pz+R'\). Its size is therefore
\(\operatorname N(\mathfrak d)\). Writing \(PR'/R'\) without
adding \(R'\) would not define a quotient in general.

For equal scalar child kernels \(\Lambda_a=\Lambda_b=\rho^hR'\),
the quotient controlling exact Schur-residue enumeration is

\[
\Lambda_b/(\Lambda_b\cap P^{-1}\Lambda_a).
\]

Scaling by \(\rho^h\) identifies it with \(R'/\mathfrak d\),
so its size is unchanged by the common depth. Literal enumeration of
all those residues is already exponential in field degree at any
nonzero such rank-one edge.

If the denominator is supported ONLY at the dyadic prime,
\(\mathfrak d=(1-\eta)^c\), its norm is \(2^c\). Hence

\[
\boxed{c\ge d/2.}
\tag{3}
\]

This last conclusion requires the purely dyadic hypothesis. An odd
denominator is a different obstruction, not a dyadic valuation:
\(P=(1+\eta)/3\), for example, satisfies (1) and has all conjugate
absolute values below one, but its denominator has no dyadic part.
Multiplying by powers of \(1-\eta\) never clears its odd denominator.

Thus a proposed hereditary small-dyadic-depth optimizer is not a
uniform route through coupled high-degree rank-one edges. In the
polynomial-height regime, \(d\) is much larger than a polylogarithm
of full input length, and (3) rules out that small-depth premise.
If the degree itself is only polylogarithmic in input length, ordinary
fixed-dimension methods already fit a quasipolynomial bound. Orthogonal
edges \(C=0\) are excluded from the theorem and can descend directly.

## What the bound does and does not require algorithmically

The quartic Pell example in [SYMBOLIC_RESPONSES.md](SYMBOLIC_RESPONSES.md)
has a large fractional image and many real response pieces, yet its
response is evaluated by a few floors. The diagonal syndrome DP and
quartic response implementations likewise depend polynomially on bit
length, not on the numerical period. This distinction is essential:
large image cardinality rules out enumerating all its elements within
the target time, but says nothing by itself against symbolic arithmetic,
coherent circuit evaluation, or a different exact optimizer.

This bound counts algebraic residue classes, not integer-extendable
low-energy states. Promise-sensitive pruning might discard most classes;
the theorem does not exclude such a procedure.

A general algorithm still needs to minimize the remaining coupled
periodic correction, or otherwise construct a short vector. A known
period, efficient group arithmetic and an efficiently evaluated
response do not supply a success probability or an exterior search
procedure. Those are the remaining constructive obligations.
