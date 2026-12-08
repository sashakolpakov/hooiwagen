# Exact minimum transfer through a canonical quadratic-site algebra

For a projective unimodular binary marked lattice, the reduced two-site
support obtained from quartic canonical vanishing is an orthogonal
pair at every embedding. Its diagonal algebra gives an exact unary
CM-order presentation of the ORIGINAL lattice. Every original
vector, energy and minimum is preserved; one need not prove that
an original minimum lies on either individual extension site.

This is stronger than tracing a vector from an arbitrary extension
line. It retains the actual multiplier order and its complete
fractional lattice, including conductor constraints. It does not
replace them by the maximal order, and it does not supply an
exact-SVP algorithm for an arbitrary unary CM-order metric.
The ordinary dimension stays \(2n\). Existence of some balanced
quadratic-field presentation is already generic; the canonical
argument aligns its SPECIFIC acquired site algebra with the metric.

The original oriented proof below treats a free source. The subsequent
[determinant twist](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
extends the transfer to nonfree inputs using a rational antiunitary on
the canonical space, without assuming an integral determinant orientation.
The [automatic quartic theorem](QUARTIC_RANK_TWO_AUTOMATIC_VANISHING.md)
supplies the vanishing premise whenever the first piece has rank at most
two. The [quadratic branch](QUADRATIC_CANONICAL_ENDPOINT_BRANCH.md)
also acquires such an order when the first invariant-square piece has
rank two. The later [commutator construction](QUARTIC_RANK_THREE_COMMUTATOR_ORDER.md)
acquires a metric-compatible quadratic order for every first quartic
piece of rank three, with a dimension-only bound on its actual order
discriminant. The [spectral construction](QUARTIC_SPECTRAL_PAIR_BANK.md)
does so for rank four when its cubic resolvent is reducible over the
real base field. Both constructions use the same exact whole-lattice
transfer below. Exact order optimization remains unpriced; the
irreducible cubic and full semistable quartic cases remain separate.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review, including the generic construction and
revised provenance, and returned PASS. No mathematical program,
source call, experiment, build or replay was executed.

## Input and the acquired quaternionic isometry

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\geq4\) dyadic,
\(R=\mathcal O_K\), and \(F=K^+\). Let \(L\) be a free
rank-two \(R\)-module with positive integral invariant metric
\[
 q(x)=\frac1n\operatorname{Tr}_{K/\mathbb Q}H(x,x),
 \qquad \det G_L=1.
 \tag{1}
\]
A free basis need not be supplied with the original Gram and mark.

The existing [symmetry-shell construction](../../SYMMETRY_SHELL_MEASUREMENTS.md#determinant-readings)
acquires an isometric determinant orientation
\(\operatorname{vol}:\det_R L\longrightarrow R\). Its proof
uses the dyadic real-unit signature property and the
prescribed-generator algorithm on the ORIGINAL determinant line,
acquired from the projective presentation. Unimodularity then
defines an integral conjugate-linear map \(T\) by
\[
 H(y,Tx)=\operatorname{vol}(x\wedge y).
 \tag{2}
\]
It is antiunitary, preserves \(L\), and satisfies \(T^2=-1\).
All these identities can be checked in the original coordinates.
In a determinant-one Hermitian chart it is the usual quaternionic
antiunitary. In an arbitrary free chart, \(\det H\) is a totally
positive real unit, not necessarily literally one; the acquired
orientation supplies the needed unit normalization.

This orientation step is an existing deterministic polynomial
bit-cost operation in the stated free unimodular family. It does
not require an unpriced search for a free basis. More generally
the argument below applies whenever such an integral antiunitary
\(T\) has already been acquired and verified.

Let \(S\) be the first canonical submodule of \(\Gamma_R^4L\).
Assume its middle catalecticant vanishes identically. The
[quartic common-support theorem](QUARTIC_CANONICAL_COMMON_ANNIHILATOR.md)
gives either a projective pure-power line or a unique common
reduced support of two sites, defined over \(K\). Its canonical
source cost and exact singularity test remain separately charged.

## The canonical sites are an orthogonal pair

The induced fourth tensor action of \(T\) is an integral ordinary
isometry of \(\Gamma_R^4L\). It preserves the canonical first
piece by uniqueness. The minimal reduced apolar support is
intrinsic to that piece, so it too is preserved.

At each complex embedding, \(T\) has no fixed projective line.
Indeed \(Tx=\lambda x\) would imply
\(-x=T^2x=|\lambda|^2x\). Consequently the pure-power-line
alternative is impossible in this setting. On a two-site support,
\(T\) exchanges the two sites. Moreover
\[
 H(x,Tx)=0,
 \tag{3}
\]
either directly from (2) or from antiunitarity and \(T^2=-1\).
Thus the two sites are orthogonal at every embedding, even when
neither is an original \(K\)-line.

For rank two the common quadratic is unique: some member has
middle rank two and hence a one-dimensional quadratic kernel.
For a rank-one nonpure piece its middle rank is two as well.
This is why preservation of the canonical piece preserves the
same pair, rather than merely some chosen annihilator.

## Constructing the quadratic algebra without choosing a root

Let \(V=L\otimes_R K\). The \(K\)-algebra of endomorphisms
diagonal on the two sites is a quadratic etale algebra
\[
 E\subset\operatorname{End}_K(V).
 \tag{4}
\]
It is acquired by exact field linear algebra without enumerating
extension embeddings. Write the common site equation as
\(g(X,Y)=AX^2+BXY+CY^2\), and put
\[
 M=\begin{pmatrix}-B&-2C\\2A&B\end{pmatrix},
 \qquad M^2=(B^2-4AC)I,\qquad
 \det[v,Mv]=2g(v).
 \tag{5}
\]
The squarefree hypothesis makes \(B^2-4AC\ne0\).
Thus \(M\)'s two eigenlines are exactly the sites. Its centralizer,
acquired by the linear equations \(ZM=MZ\), is \(K[M]\), of
dimension two, and is the complete algebra (4).

If \(g\) is irreducible, \(E\) is a field of degree two over \(K\).
If it splits, \(E\simeq K\times K\). Orthogonality of the sites
implies that the Hermitian adjoint preserves \(E\). Write this
positive involution as \(a\mapsto a^\dagger\).

At every embedding of \(K\), an orthogonal eigenbasis identifies
the involution with componentwise conjugation of the two
eigenvalues. Hence for every embedding \(\tau:E\to\mathbb C\),
\[
 \tau(a^\dagger)=\overline{\tau(a)}.
 \tag{6}
\]
In the irreducible case \(E\) is a CM field: its fixed field
\(E^+\) is totally real and has index two. It contains \(F\),
with \([E^+:F]=2\), and \(E=K E^+\). In the split case this
is the CM algebra \(K\times K\) with componentwise conjugation.

The involution is computable from the written Hermitian matrix
and the basis \(1,M\); membership of the adjoint in their
span is an exact linear test. No assumption that \(E\) is
cyclotomic, dyadic, or a prescribed quadratic extension is made.

## The actual order, ideal and metric

Compute the full multiplier order
\[
 \mathcal O=E\cap\operatorname{End}_{\mathbb Z}(L).
 \tag{7}
\]
In the original integer basis of \(L\), this means taking those
rational combinations of a basis of \(E\) whose matrices have
integer entries. It is a full lattice in \(E\), acquired by
integer normal forms, and multiplication is inherited from the
matrix algebra. It contains \(R\).

Because the original lattice is unimodular, the adjoint of an
integral endomorphism is integral. Consequently
\(\mathcal O^\dagger=\mathcal O\). By (6) it is a CM-order,
with its involution written explicitly. Computing the maximal
order of \(E\) is unnecessary.

In the field case choose any nonzero \(v\in V\). The map
\(\phi:E\to V\), \(a\mapsto av\), is an isomorphism.
For the split case choose a cyclic vector with nonzero
projections to both sites; testing three distinct combinations
of a \(K\)-basis suffices. Compute exactly
\[
 I=\phi^{-1}(L)\subset E.
 \tag{8}
\]
This is the full original fractional \(\mathcal O\)-lattice,
with multiplier order precisely \(\mathcal O\). Its written
ordinary basis gives a bijection with original lattice words.
It is not replaced by \(\mathcal O_E I\), by a free lattice,
or by the direct sum of its two spectral projections.

Adjoint compatibility and the nondegenerate trace pairing give
a unique \(\beta\in E\) such that
\[
 H(\phi(a),\phi(b))
       =\operatorname{Tr}_{E/K}(\beta a b^\dagger).
 \tag{9}
\]
To acquire it, evaluate \(H(av,v)\) on a \(K\)-basis of \(E\)
and solve the two-dimensional trace-pairing system. Hermitian
symmetry gives \(\beta^\dagger=\beta\). Positivity on the two
orthogonal components at every embedding gives total positivity.

Since \([E:\mathbb Q]=2n\), equations (1) and (9) become
\[
 q(\phi(a))
   =\frac1n\operatorname{Tr}_{E/\mathbb Q}(\beta a a^\dagger)
   =\operatorname{av}_E(2\beta a a^\dagger).
 \tag{10}
\]
For a product algebra the trace and average use the same total
dimension \(2n\). Therefore
\[
 \mu(L,q)=
 \min_{0\ne a\in I}\operatorname{av}_E(2\beta a a^\dagger).
 \tag{11}
\]

This is an equality of the complete point sets and metrics,
not only a promise concerning a captured extension direction.
The map \(\phi\) and its inverse recover original words exactly.
Any candidate is checked against the original membership and Gram.

There is also a literal extension-line version in the nonsplit case.
Let \(P_+\) project onto one of the two orthogonal sites after extending
scalars to \(E\), write \(q_E\) for the extended normalized-trace metric
on \(V\otimes_K E\), and retain the actual image \(M=P_+L\). If \(\sigma\)
is the nontrivial automorphism of \(E/K\), then
\[
 x=z+\sigma z,\qquad q_K(x)=2q_E(z),\qquad z=P_+x.
\]
Thus an exact minimum of this projected site lattice always recovers an
original minimum by trace. The ordinary dimension remains \(2n\), and
the actual order and membership constraints remain present. The
[projector descent proof](QUADRATIC_PROJECTOR_MINIMUM_DESCENT.md)
gives the exact image, metric normalization and polynomial-cost inverse.
This supplies the requested minimum recovery over the quadratic
extension without requiring that an original minimum occupy a site.

## The quadratic ideal is invertible over its multiplier order

There is an elementary extra fact specific to this quadratic
extension of the Dedekind base \(R\). The ideal \(I\) is
invertible over its actual multiplier order. This is a statement
about the module; it is not the stronger metric compatibility
needed for an invertible CM-order lattice in the prescribed-norm
algorithm.

Localize at a prime of \(R\), with DVR \(D\), and work in the
quadratic etale algebra over its fraction field. Choose a regular
primitive element \(v\) of \(I_D\) and complete it to a \(D\)-basis
\(v,w\). Such a choice exists also in the split case: among
three distinct combinations of a module basis, at most two lie
on a zero-divisor line. After scaling by \(v^{-1}\), write
\[
 J=D+D\tau,\qquad
 \tau^2=t\tau-u,\qquad
 dD=D+Dt+Du.
 \tag{12}
\]
Here \(dD\) is a fractional principal ideal containing \(D\).
An element of the multiplier order must lie in \(J\), since
\(1\in J\). Multiplication by \(\tau\) then shows directly that
\[
 (J:J)=D+d^{-1}D\tau.
 \tag{13}
\]

Let \(\sigma\) be the nontrivial \(K\)-linear involution of \(E/K\),
which exchanges the two sites. It is distinct from the positive
involution \(\dagger\), which conjugates scalars of \(K\).
Since \(\sigma(\tau)=t-\tau\),
\[
 J\,\sigma(J)
   =D+Dt+Du+D\tau
   =d(D+d^{-1}D\tau).
 \tag{14}
\]
Thus \(J^{-1}=d^{-1}\sigma(J)\) over its multiplier order.
Localization proves invertibility of \(I\) over \(\mathcal O\).
This is the usual quadratic-order phenomenon, not a claim for
arbitrary higher-degree orders.

The inverse can be acquired globally as the colon
\((\mathcal O:I)\), and the equality
\(I(\mathcal O:I)=\mathcal O\) can be checked by integer normal
forms. No local factorization or principal generator is needed
for this computation. In particular, invertibility does not
permit replacing \(I\) by \(\mathcal O\).

## Written cost and the remaining optimization

After the already priced canonical acquisition, every new operation
above has polynomial cost in \(n\) and the full written input
length, with an absolute bit exponent. The algebra has dimension
two over \(K\) and \(2n\) over \(\mathbb Q\). Rational nullspaces,
centralizers, trace-pairing solves and integer preimage normal
forms have polynomial output height. The multiplier order may
have large numerical discriminant or conductor; only their written
bits are charged. No conductor-residue enumeration is included.

The subsequent [endpoint different calculation](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md)
adds a restriction specific to this canonical site algebra. If
\(D=|N_{K/\mathbb Q}\operatorname{disc}(\mathcal O/R)|\), its
saturated degree-\(k\) endpoint bank has determinant \(D^{k-1}\).
The first canonical quartic slope gives \(D^{15}\leq96^{2n}\),
or the stronger \(D^5\leq3^n\) in rank one. Thus the numerical
discriminant and conductor are bounded in terms of dimension alone;
their bounds still permit exponential size.

The dyadic published approximation theorem may still be applied
to the original rank-two \(R\)-presentation. It cannot simply be
relabelled as an exact unary solver over the new field \(E\).
The new canonical discriminant bound excludes the next dyadic
cyclotomic field in this branch. For a separately constructed field
presentation, maximal-order stability must still be checked rather
than assumed; enlarging the order can change the point set.

[Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3#S1.Thmtheorem3)
does give deterministic polynomial prescribed-generator recognition
for a CM-order \(\mathcal O\), a fractional ideal \(J\), and a
specified totally positive \(w\) satisfying
\(J J^\dagger=\mathcal O w\). It is not an algorithm minimizing
(11). The distinction between invertible modules and invertible
metric lattices is explicit in their Sections 4 and 10.

For example, the original constant Hermitian profile six becomes
\[
 \operatorname{Tr}_{E/K}(\beta a a^\dagger)=6,
 \tag{15}
\]
not a prescribed value of \(a a^\dagger\) in \(E^+\). The
subsequent [codifferent menu](TRACE_PROFILE_CODIFFERENT_MENU.md)
acquires the exact finite positive-value set and a complete ideal
allocation fallback. Its proved cost is exponential in dimension;
quasipolynomial selection remains unproved. The CM transfer removes an extension
site-capture requirement for the exact reinterpretation, but
does not price the resulting unary optimization.

## Exact dyadic extension and a useful two-times-minimum line cap

There is also an older exact scalar-extension identity, independent
of the canonical-site construction. Put
\[
 K'=K(\eta),\quad\eta^2=\zeta_{2n},\quad
 R'=R\oplus\eta R,\quad L'=R'\otimes_R L.
 \tag{16}
\]
Extend \(H\) to \(K'\), and use its normalized trace metric.
Every point of the ACTUAL extended module has a unique expression
\(a+\eta b\), with \(a,b\in L\), and
\[
 q_{K'}(a+\eta b)=q_K(a)+q_K(b).
 \tag{17}
\]
The cross terms have relative trace zero and \(\eta\bar\eta=1\).
Consequently \(\mu(L')=\mu(L)\), and any shortest extended word
has exactly one nonzero coefficient block, which decodes to an
original minimum. This exact upward identity is already proved
in [quadratic extension fibers](../../QUADRATIC_EXTENSION_FIBERS.md#two-choices-of-extension).

The [exact coefficient-shell doubling theorem](../../EXACT_COEFFICIENT_SHELL_DOUBLING.md)
goes further: it constructs a coefficient-metric module after
one conductor doubling that preserves the entire first shell and
all grades through \((2-\varepsilon)\mu\). Its four-square
construction and expected polynomial bit cost are separately
proved there. Neither version supplies exact unary SVP.

If an acquired nonsplit site field is identified with this
particular \(K'/K\), let \(\ell\subset V\otimes_K K'\) be one
of its site lines. Since \(\ell\) has no nonzero \(K\)-point,
every nonzero \(z=a+\eta b\in \ell\cap L'\) has both \(a,b\ne0\).
Thus any such word satisfying
\[
 q_{K'}(z)\leq2\mu(L)
 \tag{18}
\]
has \(q(a)=q(b)=\mu(L)\), by (17). This is a useful exact
extraction rule at twice the original minimum.

There is no assertion that the actual site intersection contains
a word through (18), or that the available unary approximation
routine reaches it. Orthogonal spectral projectors may have
nonintegral denominators. Replacing the intersection by a larger
ideal would not prove the needed cap bound. The exact full-lattice
transfer (11) does not depend on this optional line-cap route.
In particular, the projected image \(P_+L\) above is a different
lattice from this intersection. Its exact minimum has unconditional
trace recovery; the intersection alone can have a much larger minimum,
as the explicit orthogonal-site example in the
[projector note](QUADRATIC_PROJECTOR_MINIMUM_DESCENT.md) demonstrates.

## Generic balanced constructions and prior scope

The existence of a unary CM-field reinterpretation alone is
not special to canonical vanishing. Here is a simple generic
constructor within the present unimodular binary input class.
Hermitian elimination over \(K\) gives the diagonal form
\(\operatorname{diag}(\alpha,\beta_0)\), with
\(\alpha,\beta_0\in F\) totally positive. Put \(d=\alpha\beta_0\).
If \(d\) is nonsquare in \(K\), the matrix
\[
 M_0=\begin{pmatrix}0&\beta_0\\\alpha&0\end{pmatrix},
 \qquad M_0^2=dI
 \tag{19}
\]
is selfadjoint for that diagonal metric and generates the
quadratic CM field \(K(\sqrt d)\).

If \(d=u^2\) in \(K\), then \(u\in F\): every embedding of \(u\)
is real because every embedding of \(d\) is positive. Instead use
\[
 M_1=\begin{pmatrix}2u&\beta_0\\\alpha&-2u\end{pmatrix},
 \qquad M_1^2=5u^2I.
 \tag{20}
\]
It too is selfadjoint. The field \(K(\sqrt5)\) is genuinely
quadratic, since a dyadic cyclotomic field cannot contain the
quadratic field ramified at five. Thus (19) or (20), transported
back through the Hermitian elimination, always supplies a
quadratic CM field stable under adjoint, generated over \(K\)
by a selfadjoint endomorphism. The square
test and all matrices have polynomial written-bit cost.

The actual-order, ideal and trace-metric construction (7)--(11)
then applies without a canonical-subspace premise. Unimodularity
is still used for adjoint stability of the multiplier order;
no broader nonunimodular order statement is inferred here.
This is a generic exact reinterpretation, not a dimension
reduction or an exact optimization algorithm.

The earlier [symmetric extension correction](../../SYMMETRIC_EXTENSION_CORRECTION.md#transferring-the-metric)
already constructs a metric-adapted CM field after Hermitian
elimination, transports the original lattice exactly, and keeps
the correction to a larger symmetric ambient ideal explicit.
Thus neither metric-adapted field transfer nor its minimum
identity is claimed as new in isolation. The canonical result
is that the algebra defined by its PARTICULAR two sites has
the needed adjoint compatibility; one need not replace it by
a generically chosen algebra.

For any written quadratic extension \(K(\xi)/K\), the coordinate
identification \(a+\xi b\leftrightarrow(a,b)\) can transport the
positive form \(q(a)+q(b)\) and the lattice \(L\oplus L\)
exactly. Such a pulled-back form need not be Hermitian for
multiplication by the extension field. A field label alone does
not justify a unary CM-ideal solver. Here the orthogonal
canonical sites and the adjoint-stable algebra prove that
additional compatibility, giving the trace form (9).

Similarly, the [Wronskian note](BINARY_WRONSKIAN_DIRECTION_READOUT.md#why-an-irreducible-extension-site-is-not-an-original-cut)
correctly says that tracing arbitrary vectors from one extension
site does not acquire a proper original direction or preserve
its energy. The present special structure does not contradict
that observation: it acts with the complete quadratic algebra
on every original word and retains its exact multiplier lattice.

The determinant orientation and quaternionic antiunitary are
credited to [symmetry-shell measurements](../../SYMMETRY_SHELL_MEASUREMENTS.md).
Exact endomorphism-order and colon arithmetic already appears in
[endomorphism-twist acquisition](../../ENDOMORPHISM_TWIST_ACQUISITION.md).
The [quaternion ideal descent](../../QUATERNION_IDEAL_DESCENT.md)
and [CM packet order analysis](../sparse-prime-charts/CM_PACKET_TYPE_FIBERS.md)
also distinguish actual ideals and orders from an unpriced
prescribed-norm or ideal-selection problem.

The new canonical composition is reduced support, its forced
orthogonality under \(T\), and the exact original-lattice
interpretation using that acquired algebra. Canonical vanishing
is a premise for this distinguished choice; (19)--(20) show
that an unspecified balanced quadratic presentation is available
generically. Arbitrary unary CM-order optimization remains unpriced.
The global unconditional QP exact-SVP objective is not completed.

Full saved-text reviews by the root, proof auditor, Socratic peer
and as-of auditor are complete with PASS, including (19)--(20).
Only this new analytic note was edited; no mathematical execution
or replay accompanied it.
