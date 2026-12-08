# Folded modular energy costs and their shared budget

Alexander Kolpakov

This audit concerns the joint modular costs in
[Folded physical word decoding](FOLDED_PHYSICAL_WORD_DECODING.md).
One supplied low-degree polynomial has a priced physical root procedure.
The question here is whether the projected-cost multiplicities and
whole-module test uniformly acquire such a polynomial. They do not:
on most canonical unitary ideal classes,
every small ideal guard has a long dual minimum. Covering transference
makes every small projected residue tuple cheap, even under a shared full
Loewner budget. For the stated multiplicity recipe this forces failure of
the whole-module determinant test at the actual minimum.

This permits input-dependent integral lifts, projections and weights.
It does not concern arbitrary nonlinear constraints, a different use of
the canonical filtration, or general exact SVP algorithms.

## A robust version of the ideal-class minimum bound

Let \(n\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(F=K^+\),
and use the normalized coefficient metric
\[
 q(x)=\frac1n\operatorname{Tr}_{K/\mathbb Q}(x\bar x).
\]
Let \(\mathcal H\) be the subgroup of ordinary ideal classes represented
by \(I=J/\bar J\). Such an \(I\) satisfies \(I\bar I=R\); its coefficient
lattice is integral and selfdual, with squared determinant scale one.

**Robust minimum lemma.** For each fixed \(a\ge0\) there are
\(c=c(a)>0\) and \(c'>0\) such that, for all sufficiently large \(n\),
outside a proportion \(e^{-c'n}\) of classes in \(\mathcal H\),
\[
 \mu(A^{-1}I)>cn
 \quad\text{for every integral ideal }A
              \text{ with }NA\le e^{an}.                    \tag{1}
\]
This holds for every unitary representative of each surviving class.
It also bounds the duals of all guarded lattices \(AI\), since
\[
                         (AI)^\#=\bar A^{-1}I.              \tag{2}
\]
Representatives can have polynomial written bit length, as in the
[ideal-class minimum theorem](../../IDEAL_CLASS_MINIMUM.md).

For the proof, if \(0\ne x\in A^{-1}I\) has energy at most \(T\), put
\[
 h=x\bar x,\qquad C=(x)AI^{-1}.
\]
Then \(C\) is integral and
\[
 C\bar C=(h)A\bar A,\qquad [I]=[A][C]^{-1}.                  \tag{3}
\]
The real lattice containing \(h\) is exactly
\[
       (A\bar A)^{-1}\cap F=(N_{K/F}A)^{-1}.
\]
It has \(NA\) cosets of \(O_F\). The translated-cell proof in the
ideal-class theorem bounds the number of elements of any one coset with
mean absolute value at most \(T\) by
\[
                      [C_0(1+T/\sqrt n)]^{n/2}.             \tag{4}
\]
The orthogonal real integral basis has lengths \(1,\sqrt2\); its centered
cells have mean-radius \(O(\sqrt n)\), independently of the translate.
Cells around the requested points are disjoint and lie in the mean ball
enlarged by this radius.

The integral ideal \(D_h=(h)A\bar A\) has norm at most \(T^n(NA)^2\).
For \(T=cn\) and \(NA\le e^{an}\) it has \(e^{O_a(n)}\) ideal divisors:
odd prime ideals have norm at least \(2n+1\), so the sum of odd exponents
is \(O_a(n)\); the unique dyadic exponent adds only a polynomial factor
to the divisor count. By (3), each divisor accounts for at most one
possible class of \(I\).

Uniformly in \(n\), \(\zeta_K(2)=O(1)\). The unique dyadic Euler factor
is \(4/3\); odd prime-ideal norms are \(1\bmod 2n\), with at most \(n\)
primes of any given norm. Their log Euler product is bounded by
\(2n\sum_{j\ge1}(1+2nj)^{-2}=O(1)\).
Consequently there are \(O(H^2)\) integral ideals through norm \(H\),
and \(\sum_{NA\le H}NA=O(H^3)\). This count already appears in
[commensurable orthogonal recognition](../../COMMENSURABLE_ORTHOGONAL_SVP.md#recognition-at-fixed-ring-rank).

Sum (4) over \(NA\le e^{an}\), charge the divisors, and compare with the
earlier bound \(|\mathcal H|\ge n^{n/4}e^{-O(n)}\).
The exceptional fraction is at most
\[
                  e^{O_a(n)}[C_1(c+n^{-1/2})]^{n/2}.
\]
Choosing \(c(a)\) sufficiently small proves (1). Counting an existential
bad representative already proves the assertion for every unitary
representative. No sampler or recognition of a typical class is assumed.

## Every small projected residue tuple is cheap

Fix a class satisfying (1). For a guard \(A_iI\), let \(W_i\) be any
rational physical subspace of dimension \(b_i\ge1\), and let \(P_i\)
be orthogonal projection. The projected lattice
\(\Lambda_i=P_i(A_iI)\) satisfies
\[
                       \Lambda_i^*=(A_iI)^\#\cap W_i.
\]
Its nonzero dual vectors have squared length greater than \(cn\).
Banaszczyk's Euclidean covering transference bound gives
\[
 \rho(\Lambda_i)\lambda_1(\Lambda_i^*)\le b_i/2,\qquad
                  \rho(\Lambda_i)^2\le\frac{b_i^2}{4cn}.     \tag{5}
\]
Here \(\rho\) is covering radius; \(\mu\) elsewhere is squared minimum.
This is classical transference, not a new sampling algorithm.
[Banaszczyk, Theorem 2.2](https://doi.org/10.1007/BF01445125) ·
[Transference proof and stronger asymptotic constants](https://arxiv.org/pdf/1907.09020)

Every full residue class \(x+A_iI\) therefore has projected minimum
\[
              \min_{y\in x+A_iI}\|P_i y\|^2
                           \le\frac{b_i^2}{4cn}.            \tag{6}
\]
The minimizing lifts may differ across \(i\); they need not agree in
one short full lattice word.

This includes the precise relaxed costs in the folded proposal.
In a written basis of \(I\) with Gram \(G\), let \(M_i\) be a
full-row-rank integral lift of the \(b_i\)-symbol map modulo a split
prime \(p\). Its kernel modulo \(p\) is \(A_iI\), where \(A_i\) is the
product of the component sites. Define
\[
 S_i=(M_iG^{-1}M_i^{\mathsf T})^{-1},\qquad
 d_i(u)=\min_{z\in u+p\mathbb Z^{b_i}}z^{\mathsf T}S_i z.
\]
Every vector \(G^{-1}M_i^{\mathsf T}v/p\), \(v\in\mathbb Z^{b_i}\),
lies in \((A_iI)^\#\). The dual of \(p\mathbb Z^{b_i}\) with metric
\(S_i\) is isometric to this row lattice. Hence
\[
             \max_{u\in\mathbb F_p^{b_i}}d_i(u)
                           \le\frac{b_i^2}{4cn}.            \tag{7}
\]
This holds for every integral lift, including lifts selected from the
full marked Gram. Enforcing the actual integer row image instead of
the relaxed lattice \(p\mathbb Z^{b_i}\) still satisfies (6).

Allow any finite collection of nonnegative weights with
\[
                \sum_i\lambda_i M_i^{\mathsf T}S_iM_i\preceq G.
\]
Each normalized summand is a rank-\(b_i\) orthogonal projector.
Thus \(\sum_i\lambda_i b_i\le n\), and, with \(b_*=\max_i b_i\),
\[
                \sum_i\lambda_i\max_u d_i(u)\le\frac{b_*}{4c}. \tag{8}
\]
Every complete native residue message passes this summed modular energy
test when \(B>b_*/(4c)\). No union bound on rows or weights is needed;
they may depend on the entire input and on earlier computations.

For polylogarithmic width and quasipolynomial numerical \(p\), guard
norms \(p^{b_i}\) are \(e^{o(n)}\), so (1) applies with \(a=1\).
Equation (8) is \(o(n)\), whereas the true minimum exceeds \(cn\).
All messages pass even at the empty cutoff \(B=cn/2\), and also at the
true minimum, for sufficiently large \(n\).

## The proposed multiplicity recipe cannot pass its test

Use the primary interpolation notation: distinct interpolation primes
\(\mathfrak p_i\) over \(p\), common window width \(b\), total polynomial
degree \(1\le k<p\), and \(D=\binom{k+b}{b}\). Physical component windows
may overlap; the interpolation primes in the index calculation must be
distinct. Let
\[
 e_i(u)=\max\{0,\lceil t(c_i-\lambda_i d_i(u))\rceil\},\qquad
 S_0=\left\lceil t\left(\sum_i c_i-B\right)\right\rceil,\quad t>0.
\]
If \(\sum_i\lambda_i\max_u d_i(u)\le B\), put \(r_i=\min_u e_i(u)\).
Then, including the ceiling and clipping operations,
\[
                              \sum_i r_i\ge S_0.            \tag{9}
\]

Multiplicity at least \(r_i\) at every tuple in \(\mathbb F_p^b\)
forces every normalized coefficient into \(\mathfrak p_i^{r_i}\).
Indeed, for \(r_i>0\), reduction modulo the prime vanishes on the
whole grid. Each individual degree is less than \(p\), so all reduced
coefficients vanish. Divide by a local uniformizer; the Taylor
conditions retain multiplicity \(r_i-1\). Induction proves the claim.
The ideal coefficient modules cause no change after localization.
Therefore the actual index, with all local correlations included, obeys
\[
                           \Delta\ge p^{D\sum_i r_i}.       \tag{10}
\]
The primary strict test
\[
                  2^{k/2}d_0\Delta^{1/(nD)}<p^{S_0/n}
\]
is impossible if \(2^{k/2}d_0\ge1\).
The multinomial coefficients \(C_\nu\le(b+1)^k\) give
\[
 2^{k/2}d_0\ge
 \left[\frac{2}{b+1}(bB/g)^{b/(b+1)}\right]^{k/2}.           \tag{11}
\]
On the canonical inputs \(g=1\), \(B\ge cn/2\), and polylogarithmic
\(b\), this exceeds one for sufficiently large \(n\).
Equations (8)--(11) prove failure of the whole score-and-determinant
recipe even at the true minimum, simultaneously for all its
input-selected lifts and weights in the stated guard range.

This does not invalidate the supplied-polynomial physical root lemma.
Its auxiliary Frobenius prime has residue degree \(n/2\), so its
decoding guard has norm \(P^{n/2}\), outside \(e^{an}\) for every fixed
\(a\) as \(P\) grows. Different constraints, \(k\ge p\), and an
independently justified use of the actual first slope are not excluded.

## The separate Gaussian count

On any Euclidean lattice let \(d=\dim L\),
\(g=\operatorname{covol}(L)^{2/d}\), \(s=2\sqrt g\), and use centered
discrete Gaussian weights \(e^{-\pi\|X\|^2/s^2}\) only for counting.
Poisson summation and the shifted-mass bound imply
\[
 \Pr[X^{\mathsf T}QX>B]\le
        2^{\operatorname{tr}(Q)/2}e^{-\pi B/(2s^2)}
       \quad(0\preceq Q\preceq\mathrm{Id}).                 \tag{12}
\]
This is the exponential-moment estimate already used in
[convex certificate costs](CONVEX_CERTIFICATE_COST.md).
An input-determined union of \(H=e^{o(d)}\) tests, each with trace
\(o(d)\), retains mass \(1-e^{-\Omega(d)}\) at \(B\ge c_0dg\).
The menu is fixed before the counting distribution is drawn.
Word- or label-dependent choices require a bounded union over all
histories, or another conditional argument. The adaptive theorem in
[joint projection bounds](../../JOINT_PROJECTION_BOUND.md) explicitly
charges such histories.

Truncation to \(\|X\|\le s\sqrt d\) loses at most
\(e^{-(\pi-\log2)d/2}\) mass. Also \(\rho_s(L)\ge2^d\), so each
point has probability at most \(2^{-d}\). If
\[
                          p\sqrt{\mu(L)}>2s\sqrt d,         \tag{13}
\]
distinct truncated points have distinct residues modulo \(pL\).
Thus at least \((1-o(1))2^d\) nonzero complete residue messages
survive. Their written coordinates have polynomial bit length by the
inverse-Gram bound. For fractional ideals use local ideal generators
to identify \(I/pI\); raw coefficient reduction needs a verified kernel.

This count concerns complete messages, not one short tuple. It does
not force an implicit interpolation algorithm to enumerate them.
Also (12) alone does not cover a full shared Loewner budget:
orthogonal rank-one projectors can sum to the full metric, rejecting
every nonzero word at \(B=\mu/2\). The arithmetic proof (1)--(8),
not the Gaussian union bound, gives the stronger native statement.

## A separate positive normalization of unknown relations

The later [unknown-relation operation](UNKNOWN_FOLDED_WORD_RELATIONS.md)
does not require these modular energy scores. For a supplied feature
dictionary it eliminates unknown coefficients in \(E=\mathbb Q(i)\)
by a Casoratian. Formal independence over \(E\) makes that polynomial
nonzero; dependence at a physical word makes it vanish there.
An auxiliary Frobenius place then lists residue roots. In the integral
packed chart, its Gaussian prime generator is a similarity, so
coefficient rounding reconstructs each possible word classically.
Support choices, expanded polynomial degrees and every rejected root
are included in the stated cost.

Its Cramer normalization removes dependence on an arbitrary reading
chart, while fixing the physical source anchors. Let \(W\) consist of
\(r\) independent short source vectors from the existing
[paired-frame preprocessing](../../PRIMITIVE_PAIRED_FRAMES.md#a-small-equality-for-the-pair),
and let \(A\) be its certified bounded integral reading map. In
\(r\)-lane field notation set
\[
 P=AW,\qquad D=\det P,\qquad m(x)=\operatorname{adj}(P)Ax.
\]
Then \(m(x)/D=W^{-1}x\). Replacing \(A\) by \(VA\), with
\(V\in\mathrm{GL}_r(K)\), multiplies numerator and denominator by
the same \(\det V\). A dictionary evaluated on the packed ratio
therefore describes the same source words.

The implementation uses the bounded \(A\), not an arbitrarily inflated
new chart. If the coefficients of \(P\) and \(Ax\) are bounded by \(H\),
the coefficients of \(D\) and \(m(x)\) are bounded by
\(r!n^{r-1}H^r\). At fixed \(r\) the integral packed numerator has a
polynomial numerical coefficient-energy cap. Divide its \(j\)-th
formal conjugate variable by \(\sigma^jD\) in the features. These are
field coefficients of polynomial bit height, not numerical labels to
enumerate. The substitution is invertible and commutes with the formal
shift, preserving independence and nonzero Casoratians. After unpacking
a candidate numerator, \(Ax=Pm(x)/D\) recovers the original readings;
exact source membership and energy checks remain mandatory.

For fixed \(W\) this removes the raw-chart counterexample in the primary
note. Changing \(W\) itself still changes the coordinates. Neither the
short-frame bounds nor this normalization guarantee a relation at a
minimum. The precommitted intrinsic-dictionary example at a random
Fourier endpoint excludes such a guarantee from a fixed old-shell menu;
it leaves endpoint-dependent feature selection open. This is an
input-generated normalization and a priced relation search, not an
unrestricted selector.

## Verification and remaining task

The class count, projected-cost argument, and coefficient-index
consequence were checked independently. There were no numerical
trials and no quantum algorithm was executed. This gives a family of
certified declines of the specified acquisition test, including at
a nonempty first shell; it is not a lower bound for unrestricted SVP.
The physical decoder from a supplied polynomial remains available.
An input-generated relation is not certified by this recipe. Its
acquisition through another use of the same data or other joint
arithmetic remains open. Published manuscripts are unchanged.
